<?php
/* =====================================================================
   CHAMP — CHameleon · Amyloid · Misfolding · Prion
   Front controller for the multi-track sequence predictor.

   Paste a sequence, upload a FASTA record, or give a UniProt accession ->
   chamfinder_v2.py -> three per-residue tracks + regions.

   SECURITY MODEL — deliberately identical to the hardened chamfinder.php,
   because this file is the only untrusted-input surface:
   - the sequence is normalised and validated to the standard 20 amino acids
     before it goes anywhere;
   - the compute core is spawned with proc_open() and an ARGUMENT ARRAY, so no
     shell ever parses user data, and the request arrives as JSON on stdin;
   - UniProt lookups go to a FIXED https host with a path built from an
     accession validated against the official UniProtKB pattern, and redirects
     are refused, so a submitter cannot steer the fetch;
   - results live in a CSPRNG-named job dir, mode 0750, OUTSIDE the document
     root; retrievable at ?job=<id>.

   Deployment paths are overridable by environment variable so the same file
   runs behind nginx on PROTEUS and under `php -S` locally.
   ===================================================================== */

/* PROTEUS job logging is optional: on any other host the three functions are
   simply absent and CHAMP runs standalone. */
$champ_registry = __DIR__ . '/../job_registry.php';
if (is_file($champ_registry)) {
    require_once $champ_registry;
}
if (!function_exists('record_user_job')) {
    function record_user_job(...$a) {}
    function update_user_job_status(...$a) {}
}

/* A construct panel at the 10000-record cap is roughly 100 s of compute, so the
   ceiling is raised well above what a single sequence needs. On Unix this timer
   does not count time spent waiting on a child process anyway, which is where
   nearly all of a panel run goes; nginx's fastcgi_read_timeout is the limit that
   actually bites and deploy/nginx-champ.conf sets it accordingly. */
set_time_limit(900);

define('JOBS_BASE', getenv('CHAMP_JOBS_DIR') ?: '/var/www/proteus-cmm/data/champ_jobs');
define('CORE',      getenv('CHAMP_CORE')     ?: '/opt/champ/chamfinder_v2.py');
define('PYTHON',    getenv('CHAMP_PYTHON')   ?: '/usr/bin/python3');

/* Evolutionary track: OPTIONAL second core, deliberately narrow in scope. A live
   MMseqs2 search against UniRef50 costs several minutes even for one query — the
   fixed cost of loading a 32GB database dominates — which is incompatible with
   this app's synchronous request model (CORE_TIMEOUT below). So champ_evolutionary.py
   serves this track ONLY for the 323 sequences whose UniRef50-MMseqs profile is
   already cached (an O(1) file lookup, not a live search); everything else comes
   back {"available": false} and is rendered as "not available for this sequence",
   never as an error. See benchmark/LEVEL2_PSSM_UNIREF50_MMSEQS.md. */
define('EVO_CORE',    getenv('CHAMP_EVO_CORE') ?: '/opt/champ/champ_evolutionary.py');
// champ_evolutionary.py imports level2.py, which imports scikit-learn at module
// level -- unlike the stdlib-only main core. A SEPARATE interpreter constant
// keeps that extra dependency off PYTHON, which chamfinder_v2.py's "no new
// runtime" story deliberately does not need.
define('EVO_PYTHON', getenv('CHAMP_EVO_PYTHON') ?: PYTHON);
const EVO_CORE_TIMEOUT = 10;

/* Construct-panel core: a multi-record FASTA whose records are constructs of ONE
   protein, compared against the first record. Same no-shell proc_open contract
   as the main core, on a longer leash because it scores and aligns up to a
   thousand sequences in one run (about 9 s for 1000 x 500 aa, measured).
   It shells out to EMBOSS needle for the constructs that carry an indel; see
   deploy/INSTALL.md. Where needle is absent it still resolves the pure
   truncation and pure insertion cases and marks the rest not comparable, so the
   dependency is a quality-of-result one rather than a hard requirement. */
define('PANEL_CORE', getenv('CHAMP_PANEL_CORE') ?: '/opt/champ/champ_panel.py');
/* Outer kill for the panel core. Must stay ABOVE champ_panel.py's own
   NEEDLE_TIMEOUT (480 s) so this layer's error is the one the user sees, and
   BELOW nginx's fastcgi_read_timeout so nginx never cuts the response off and
   leaves a job dir with no result. The three are 480 < 600 < 900 by design. */
const PANEL_CORE_TIMEOUT  = 600;
const PANEL_MAX_RECORDS   = 10000;
/* The aligner is the reason the reference has its own, lower length cap:
   alignment cost grows with the PRODUCT of the two lengths, so a panel of 10000
   constructs of a 2000-residue protein is already 4 x 10^10 cells. Scoring alone
   would happily take a 10000-residue reference. This cap deliberately did NOT
   rise with the record count: raising both would turn a linear increase into a
   quadratic one. */
const PANEL_MAX_WT_LEN    = 2000;
/* The cap that actually binds, and the one to change if a panel is being
   refused for a reason the record count does not explain. 5000000 residues is
   10000 constructs of a 500-residue protein. Note the two caps coincide at that
   point, exactly as 1000/500000 did before: raising PANEL_MAX_RECORDS without
   raising this one only ever buys more, shorter records. */
const PANEL_MAX_TOTAL     = 5000000;
/* Smallest score change worth calling a change rather than rounding noise. */
const PANEL_EPSILON       = 0.05;
/* Identity, over the residues a construct and the reference actually share,
   below which a record is reported but not compared. See champ_panel.py. */
const PANEL_MIN_IDENTITY  = 0.40;
/* The evolutionary track is deliberately not run on a panel: it covers only the
   323 benchmark sequences, so it would be unavailable for every construct. */
const PANEL_TRACKS        = ['amyloid', 'v2', 'cham'];

/* 20 MB. A 10000-record panel of 500-residue constructs is about 5 MB of FASTA
   text, so this leaves room for generous headers and CRLF without letting an
   upload through that the residue caps would only reject later. Must stay at or
   below php.ini's upload_max_filesize and nginx's client_max_body_size, which
   are set to 20M and 24m; PHP silently truncates a POST that exceeds its own
   limit, so a mismatch here shows up as an empty $_FILES rather than an error. */
const MAX_UPLOAD   = 20971520;
const MAX_LEN      = 10000;
const MIN_LEN      = 3;
const CORE_TIMEOUT = 20;
const WINDOWS      = [3, 5, 7];
/* The evolutionary track does NOT honour the user's window: level2.py and
   pssm_features.py both smooth at a hardwired WIN = 5, and the cached UniRef50
   profiles were built that way, so a residue it calls implicates 5 residues no
   matter what the form says. Only the chart's band footprint needs to know, but
   it needs to know per track or it would draw that track's windows at the wrong
   width. Keep in step with level2.py::WIN if that ever changes. */
const EVO_WINDOW   = 5;

/* Minimum length for a thresholded run to count as a SEGMENT.
   Thresholding a smoothed profile directly lets a single residue that grazes the
   cutoff (one Y at 0.322 against neighbours below 0.31) appear as a "region",
   which is an artefact of the smoothing rather than a prediction: amyloid and
   chameleon cores are multi-residue by definition. A run shorter than the smoothing
   window carries no independent evidence, since every value in it was computed
   from overlapping residues.
   The effective floor is max(window, MIN_REGION_LEN), so a 7-residue window
   demands 7 and a 3-residue window still demands 5. Filtering happens HERE, in
   the web layer -- chamfinder_v2.py's raw output is stored and served unchanged,
   and short runs are shown greyed rather than silently deleted. */
define('MIN_REGION_LEN', max(1, (int)(getenv('CHAMP_MIN_REGION_LEN') ?: 5)));

function min_region_len(int $window): int {
    return max($window, MIN_REGION_LEN);
}

/* Minimum sequence length at which the prion-aware (v2) track is meaningful.
   The v2 combiner is fitted on FULL-LENGTH AmyPro/CPAD-APR proteins and its
   largest weight, by a factor of three, is on Q/N richness -- which is not
   merely uninformative at peptide length but active ANTI-signal: Q/N alone
   scores AUC 0.374 on WaltzDB hexapeptides, and the combined fixed v2 score
   scores 0.513 there against 0.808 for the raw chameleon channel and 0.817 for the
   amyloid-fibril-core track (benchmark/LEVEL5_FIXED_MODEL.md).
   So below this length the track is reported as NOT APPLICABLE rather than as a
   number that is worse than the single scale it was meant to improve on.
   Without the gate, a hexapeptide submission shows the amyloid-fibril-core track
   firing and this one silent, which reads as "amyloid core but not generally
   aggregation-prone" -- the opposite of what is true.
   Like MIN_REGION_LEN this lives ENTIRELY in the web layer: chamfinder_v2.py is
   unmodified, its raw profile and regions are still stored and still served in
   the CSV and JSON downloads, and the gate is recorded there as explicit
   metadata rather than by deleting anything. */
define('V2_MIN_LEN', max(1, (int)(getenv('CHAMP_V2_MIN_LEN') ?: 15)));

/* Tracks whose PROFILE is meaningful but whose THRESHOLDED reading is not, at
   this length. Distinct from track_unavailable(): there the track has nothing to
   say and is dropped from the chart entirely; here the curve is still drawn and
   still downloadable, and only the segment calls are withheld.

   The chameleon track is the case, though NOT because the scale is uninformative
   on proteins -- that was the old reading of a pooled number and it was wrong.
   Pooled across proteins the residue AUC is 0.49, but pooling is the wrong unit:
   the tool is used one sequence at a time, and scored PER PROTEIN the same scale
   on the same data gives a median AUC of 0.68 (alpha-synuclein 0.85, tau 0.83,
   PrP 0.80). The absolute level is simply not comparable between proteins.

   What the scale cannot carry is a DECISION. Under GroupKFold by protein a global
   cut-off, a per-protein z-score and a per-protein percentile rank all reach
   held-out MCC <= 0.08: an AUC near 0.68 at this class imbalance (about 20% of
   residues annotated) does not survive being turned into a hard call.

   So above the peptide boundary CHAMP withholds calls and reports RANKING, which
   is the part that holds up -- the highest peak of the profile falls inside an
   annotated amyloid region at 2.3x chance once functional prions are set aside
   (they invert, 0.6x, the sign reversal this tool exists to document).
   See benchmark/cham_track_audit.py. */
function track_profile_only(string $key, array $d): ?array {
    if ($key === 'cham' && (int)($d['n'] ?? 0) >= V2_MIN_LEN) {
        return [
            'head'    => 'Ranked, not called',
            'why'     => 'no calibrated threshold above ' . (V2_MIN_LEN - 1) . ' residues',
            'explain' => 'The chameleon threshold is calibrated on peptides and is not '
                       . 'carried onto proteins. Within a single protein this scale does rank '
                       . 'amyloid-annotated residues above the rest - median AUC 0.68 across '
                       . 'AmyPro, 0.85 on alpha-synuclein - but its absolute level is not '
                       . 'comparable between proteins and no cut-off survives cross-validation '
                       . '(held-out MCC 0.08 or less). So the ranking is reported and the '
                       . 'decision is not: the peaks below are this protein\'s own highest, in '
                       . 'order, and are leads rather than predictions. The highest peak lands '
                       . 'inside an annotated amyloid region about 2.3 times as often as chance; '
                       . 'for Q/N-rich functional prion domains the ranking inverts.',
        ];
    }
    return null;
}

/* The N highest, non-overlapping peaks of a profile, best first.
   For a track that is ranked rather than thresholded: repeatedly take the maximum
   and claim one smoothing window around it, so the same peak cannot be reported
   twice under a different centre. Returns [start, end, score], 1-based inclusive. */
function top_peaks(array $profile, int $window, int $n = 5): array {
    $span = max($window, MIN_REGION_LEN);
    $half = intdiv($span, 2);
    $vals = array_map('floatval', $profile);
    $len  = count($vals);
    /* Masking only the claimed range is not enough: the next centre can sit just
       outside it and still drag its own window back across the boundary. So a
       candidate is admissible only if its WHOLE window is unclaimed. */
    $claimed = array_fill(0, $len, false);
    $out = [];
    for ($k = 0; $k < $n; $k++) {
        $bi = null; $bv = -INF;
        for ($i = 0; $i < $len; $i++) {
            if ($vals[$i] <= $bv) continue;
            $a = max(0, $i - $half); $b = min($len - 1, $i + $half);
            $free = true;
            for ($j = $a; $j <= $b; $j++) { if ($claimed[$j]) { $free = false; break; } }
            if ($free) { $bv = $vals[$i]; $bi = $i; }
        }
        if ($bi === null) break;
        $a = max(0, $bi - $half); $b = min($len - 1, $bi + $half);
        $out[] = [$a + 1, $b + 1, round($bv, 3)];
        for ($j = $a; $j <= $b; $j++) $claimed[$j] = true;
    }
    return $out;
}

/* Why a track cannot be read for this sequence, or null if it can.
   Two tracks can be inapplicable, for genuinely different reasons -- the
   evolutionary track for lack of COVERAGE, the v2 track because the sequence is
   outside its fitted DOMAIN -- so the reason travels with the answer instead of
   being re-derived (and mis-stated) at each of the five places that render it. */
function track_unavailable(string $key, array $d): ?array {
    if ($key === 'evolutionary' && empty($d['evolutionary_available'])) {
        return [
            'head'    => 'Not available',
            'why'     => 'no cached UniRef50 profile for this sequence',
            'explain' => 'This track only covers the 323 sequences used in the CHAMP benchmark '
                       . '(AmyPro + CPAD-APR). A live evolutionary search against UniRef50 takes '
                       . 'minutes, not seconds, so it cannot yet run for an arbitrary submitted '
                       . 'sequence. This particular sequence has no cached profile.',
        ];
    }
    if ($key === 'v2' && (int)($d['n'] ?? 0) < V2_MIN_LEN) {
        return [
            'head'    => 'Not applicable',
            'why'     => 'below ' . V2_MIN_LEN . ' residues, read the amyloid-fibril-core track instead',
            'explain' => 'This track is fitted on full-length proteins and is not validated at peptide '
                       . 'length. Its dominant channel is Q/N richness, which is anti-correlated with '
                       . 'amyloid propensity in short peptides, so at ' . V2_MIN_LEN . ' residues or '
                       . 'fewer it scores worse than the plain chameleon scale and would under-call a genuine '
                       . 'amyloid core. For a peptide, read the amyloid-fibril-core track. The raw '
                       . 'score is still in the CSV and JSON downloads.',
        ];
    }
    return null;
}

/* Is this input too short for SEGMENT-level reporting to mean anything?

   The floor above demands max(window, MIN_REGION_LEN) residues. On a long
   protein that is a mild filter. On a hexapeptide it is not a filter at all --
   it is a category error: at n=6 and window 5 a "segment" would have to span 83%
   of the input, so the amyloid core of KLVFFA (VFF, 3 residues) can never be
   called however strong it is, and the track reports "0 segments" for a peptide
   the model considers amyloidogenic.

   The fix is not a smaller floor. It is that a peptide is not a sequence to be
   localised WITHIN -- it is itself the unit of prediction, and that is how the
   model was fitted and validated: WaltzDB entries carry whole-peptide labels,
   the amyloid-core combiner was fitted on them, and the core already emits
   peptide_*_score = max(profile) for exactly this readout. Sub-segmenting a
   hexapeptide is a claim the model was never validated to make.

   The boundary is the same one V2_MIN_LEN already draws, and for a reason: both
   are asking "is this input a peptide or a protein?", and it would be incoherent
   for CHAMP to answer that twice with different numbers. The two consequences
   differ -- the prion-aware track is withheld because it was never VALID at this
   scale, while segment reporting is dropped because there is no RESOLUTION to
   localise at -- but the question is one question, so it gets one answer.

   Guarded from below by twice the segment floor, so that raising
   CHAMP_MIN_REGION_LEN or the window can never leave a sequence in segment mode
   where a conforming segment would have to span most of it. At the defaults
   (floor 5, V2_MIN_LEN 15) the guard is inactive and the boundary is simply 15. */
function peptide_mode(array $d): bool {
    $n = (int)($d['n'] ?? 0);
    return $n > 0 && $n < max(V2_MIN_LEN, 2 * min_region_len((int)($d['window'] ?? 5)));
}

/** Whole-peptide score for one track: the core's own peptide_*_score where it
    emits one, otherwise the maximum of the per-residue profile, which is the
    same quantity. Null when the track has no numbers at all. */
function peptide_score(string $key, array $d): ?float {
    if (isset($d['peptide_' . $key . '_score']) && $d['peptide_' . $key . '_score'] !== null) {
        return (float)$d['peptide_' . $key . '_score'];
    }
    $prof = $d[TRACKS[$key]['score']] ?? [];
    $vals = array_filter($prof, fn($v) => $v !== null);
    return $vals ? (float)max($vals) : null;
}

/** Split raw regions into those long enough to be segments and those that are not. */
function split_regions(array $regions, int $minLen): array {
    $kept = $dropped = [];
    foreach ($regions as $r) {
        $len = (int)$r[1] - (int)$r[0] + 1;
        if ($len >= $minLen) $kept[] = $r; else $dropped[] = $r;
    }
    return ['kept' => $kept, 'dropped' => $dropped];
}

/** Per-track kept/dropped regions for one stored result. */
function filtered_tracks(array $d): array {
    $minLen = min_region_len((int)$d['window']);
    $out = [];
    foreach (TRACKS as $k => $t) {
        $out[$k] = split_regions($d[$t['region']] ?? [], $minLen) + ['min_len' => $minLen];
    }
    return $out;
}

/* Track colours are the Okabe-Ito colour-vision-deficiency-safe palette:
   vermillion / blue / bluish-green differ in BOTH hue and lightness, so the
   three overlaid curves stay separable for the ~8% of men with red-green CVD
   and in greyscale print. The earlier red+orange pair failed both tests.

   The tracks, in display order: three primary ones plus the optional
   evolutionary fourth. Everything downstream (chart, tables,
   ribbon, CSV) is generated from this table, so adding a track later means
   editing one array rather than five code paths. */
const TRACKS = [
    'amyloid' => [
        'label'  => 'Amyloid-fibril core',
        'score'  => 'amyloid_core_score',
        'region' => 'amyloid_regions',
        'thresh' => 'amyloid_threshold',
        'colour' => '#d55e00',   // Okabe-Ito vermillion
        'blurb'  => 'Segments predicted to form the cross-β core of an amyloid fibril. Driven by chameleon propensity and hydrophobicity; fitted on WaltzDB hexapeptides.',
    ],
    'v2' => [
        'label'  => 'Aggregation (prion-aware)',
        'score'  => 'v2_score',
        'region' => 'v2_regions',
        'thresh' => 'v2_threshold',
        'colour' => '#0072b2',   // Okabe-Ito blue
        // Domain of validity stated explicitly because it is NARROWER than the
        // label suggests: fitted on full-length AmyPro/CPAD-APR proteins, this
        // track is worse than the raw chameleon scale on short peptides (AUC 0.51 vs
        // 0.81 on WaltzDB — see benchmark/LEVEL5_FIXED_MODEL.md) because its
        // largest weight is Q/N richness, which is anti-signal at peptide
        // length. Without this sentence, a peptide submission shows the
        // amyloid-fibril-core track firing and this one silent, which reads as
        // "amyloid core but not generally aggregation-prone" -- the opposite of
        // what is true (this track simply does not apply at that length).
        'blurb'  => 'General aggregation-prone regions in full-length proteins, including Q/N-rich prion-like domains that a single propensity scale misses. Fitted on AmyPro/CPAD-APR (protein-level APR/prion regime). For a short peptide or hexapeptide, use the amyloid-fibril-core track above instead. Not validated at that length and reported as not applicable below ' . V2_MIN_LEN . ' residues.',
    ],
    'cham' => [
        'label'  => 'Chameleon propensity',
        'score'  => 'cham_profile',
        'region' => 'cham_regions',
        'thresh' => 'cham_threshold',
        'colour' => '#009e73',   // Okabe-Ito bluish green
        'blurb'  => 'Rewards residues whose extended-structure propensity is high AND close to their best of helix or coil, so a residue capable of two conformations outranks one that only ever forms strand. This is what the track is for: it bolds structurally ambiguous — chameleon — segments, not every β-prone one.',
    ],
    'evolutionary' => [
        'label'  => 'Evolutionary (UniRef50)',
        'score'  => 'evolutionary_score',
        'region' => 'evolutionary_regions',
        'thresh' => 'evolutionary_threshold',
        'colour' => '#cc79a7',   // Okabe-Ito reddish purple
        'blurb'  => 'Adds a UniRef50 evolutionary profile (conservation + profile-averaged chameleon/Q-N) to the five physicochemical channels. Only available for the 323 sequences used in the CHAMP benchmark: a live search against UniRef50 takes minutes, not seconds, so it cannot run per-request for an arbitrary sequence yet.',
    ],
];

const EXAMPLES = [
    'amyloid' => ['name' => 'Amyloid hexapeptide (Aβ core)', 'seq' => 'KLVFFA'],
    'prion'   => ['name' => 'Q/N prion-like segment',        'seq' => 'QQNGNQGQGGYQQYNPQGGYQQYNPQGGYQQ'],
    // Two whole proteins, on purpose, because they fail differently and a reader
    // who only ever sees one of them draws the wrong conclusion from it.
    // α-synuclein is the canonical amyloid name and returns zero segments on all
    // four tracks at the default window: a real negative, worth showing, but on
    // its own it reads as a broken page rather than as a quiet one. Rnq1 ([PIN+],
    // the yeast prion) fills the prion-aware track (8 segments) and the
    // evolutionary one (12), and demonstrates the contrast the opening paragraph
    // claims: a Q/N prion-like domain is not an amyloid core. Both are among the
    // 323 sequences carrying a cached UniRef50 profile, which the evolutionary
    // track requires; only 136 of those produce any segment at all, so keep that
    // property in mind before swapping either one out.
    'synuclein' => ['name' => 'Human α-synuclein (140 aa)',
                  'seq'  => 'MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA'],
    'protein' => ['name' => 'Yeast Rnq1 prion (405 aa)',
                  'seq'  => 'MDTDKLISEAESHFSQGNHAEAVAKLTSAAQSNPNDEQMSTIESLIQKIAGYVMDNRSGGSDASQDRAAGGGSSFMNTLMADSKGSSQTQLGKLALLATVMTHSSNKGSSNRGFDVGTVMSMLSGSGGGSQSMGASGLAALASQFFKSGNNSQGQGQGQGQGQGQGQGQGQGSFTALASLASSFMNSNNNNQQGQNQSSGGSSFGALASMASSFMHSNNNQNSNNSQQGYNQSYQNGNQNSQGYNNQQYQGGNGGYQQQQGQSGGAFSSLASMAQSYLGGGQTQSNQQQYNQQGQNNQQQYQQQGQNYQHQQQGQQQQQGHSSSFSALASMASSYLGNNSNSNSSYGGQQQANEYGRPQQNGQQQSNEYGRPQYGGNQNSNGQHESFNFSGNFSQQNNNGNQNRY'],
];

/* ---------------------------------------------------------------- helpers */

function clip_utf8(string $s, int $max): string {
    $s = preg_replace('/[\x00-\x1F\x7F]+/', ' ', $s);
    if (preg_match('/^.{0,' . $max . '}/us', $s, $m)) return trim($m[0]);
    return trim(preg_replace('/[\x80-\xFF]+$/', '', substr($s, 0, $max)));
}

function job_dir(string $id): ?string {
    if (!preg_match('/^[a-f0-9]{32}$/', $id)) return null;   // shape-checked before touching the fs
    $d = JOBS_BASE . '/' . $id;
    return is_dir($d) ? $d : null;
}

/** Split pasted text or an uploaded file into FASTA records, headers unparsed.
    Text with no header line at all is one record with a null header, which is
    what a plain pasted sequence is. */
function split_fasta(string $raw): array {
    $raw = str_replace(["\r\n", "\r"], "\n", $raw);
    $raw = preg_replace('/^\xEF\xBB\xBF/', '', $raw);   // Word/Excel BOM

    $recs = [];
    $cur  = null;
    foreach (explode("\n", $raw) as $line) {
        $line = trim($line);
        if ($line === '') continue;
        if ($line[0] === '>' || $line[0] === ';') {
            if ($cur !== null) $recs[] = $cur;
            $cur = ['header' => ltrim(substr($line, 1)), 'body' => ''];
            continue;
        }
        if ($cur === null) $cur = ['header' => null, 'body' => ''];
        $cur['body'] .= $line;
    }
    if ($cur !== null) $recs[] = $cur;
    return $recs;
}

/** Validate and normalise one record body into a bare sequence.
    $where names the record in any error message, so a panel can say which of a
    thousand records was rejected instead of just that something was. */
function normalise_sequence(string $body, string $where = 'the sequence'): string {
    $seq = strtoupper(preg_replace('/\s+/', '', $body));
    // Residue numbering and a trailing stop are safe to drop; a GAP is not,
    // because removing it would silently renumber every residue after it.
    $seq = str_replace('*', '', preg_replace('/[0-9]/', '', $seq));

    if ($seq === '') throw new RuntimeException('No sequence was found in what you submitted.');
    if (strpbrk($seq, '-.') !== false) {
        throw new RuntimeException(ucfirst($where) . ' contains alignment gaps ("-" or "."). Please submit an ungapped sequence, because removing the gaps here would renumber every residue after them.');
    }
    if (preg_match('/[^ACDEFGHIKLMNPQRSTVWY]/', $seq, $m)) {
        $ch = $m[0];
        $extra = in_array($ch, ['B', 'Z', 'X', 'J', 'U', 'O'], true)
            ? " CHAMP's scales are defined only for the standard 20 amino acids, so ambiguous or non-standard residues ($ch) cannot be scored."
            : '';
        throw new RuntimeException("Unexpected character '" . htmlspecialchars($ch, ENT_QUOTES) . "' in " . $where . '.' . $extra);
    }
    if (strlen($seq) > MAX_LEN) {
        throw new RuntimeException(ucfirst($where) . ' is ' . number_format(strlen($seq)) . ' residues long; the limit is ' . number_format(MAX_LEN) . '.');
    }
    return $seq;
}

/** Normalise pasted text / a single-record file into one bare sequence. */
function parse_sequence(string $raw, ?string &$label): string {
    $recs = split_fasta($raw);
    if (count($recs) > 1) {
        throw new RuntimeException('That looks like a multi-sequence FASTA file. CHAMP analyses one sequence per run here, so please submit a single record, or upload the file on the Upload FASTA tab to compare a set of constructs against the first record.');
    }
    if (!$recs) throw new RuntimeException('No sequence was found in what you submitted.');
    if ($recs[0]['header'] !== null && $recs[0]['header'] !== '') {
        $label = clip_utf8($recs[0]['header'], 120);
    }
    return normalise_sequence($recs[0]['body']);
}

/**
 * Parse a multi-record FASTA into a construct panel.
 *
 * One bad record does not fail the submission. A panel is a set of constructs
 * assembled by hand, and rejecting all 400 of them because record 217 carries a
 * selenocysteine helps nobody: the bad record is set aside with its reason and
 * shown as skipped in the report. The FIRST record is the exception, since it is
 * the reference everything else is measured against and there is no panel
 * without it.
 */
function parse_records(string $raw): array {
    $recs = split_fasta($raw);
    if (count($recs) > PANEL_MAX_RECORDS) {
        throw new RuntimeException('The file holds ' . number_format(count($recs))
            . ' records; a construct panel is limited to ' . number_format(PANEL_MAX_RECORDS) . '.');
    }
    $out = ['records' => [], 'skipped' => []];
    $total = 0;
    foreach ($recs as $i => $r) {
        $label = ($r['header'] !== null && $r['header'] !== '')
               ? clip_utf8($r['header'], 120) : 'record ' . ($i + 1);
        try {
            $seq = normalise_sequence($r['body'], 'record ' . ($i + 1) . ' (' . $label . ')');
        } catch (RuntimeException $e) {
            if ($i === 0) {
                throw new RuntimeException('The first record is the reference every other '
                    . 'construct is compared against, so it has to be usable. ' . $e->getMessage());
            }
            $out['skipped'][] = ['i' => $i, 'label' => $label, 'reason' => $e->getMessage()];
            continue;
        }
        $total += strlen($seq);
        if ($total > PANEL_MAX_TOTAL) {
            throw new RuntimeException('The panel passes ' . number_format(PANEL_MAX_TOTAL)
                . ' residues in total at record ' . ($i + 1) . '. Please split it into smaller panels.');
        }
        $out['records'][] = ['label' => $label, 'seq' => $seq];
    }
    if (!$out['records']) throw new RuntimeException('No usable sequence was found in that file.');
    if (strlen($out['records'][0]['seq']) > PANEL_MAX_WT_LEN) {
        throw new RuntimeException('The reference sequence is ' . number_format(strlen($out['records'][0]['seq']))
            . ' residues long. A construct panel aligns every record against it, and that cost grows with the '
            . 'product of the two lengths, so the reference is limited to ' . number_format(PANEL_MAX_WT_LEN)
            . ' residues here. A single sequence of up to ' . number_format(MAX_LEN) . ' is still fine.');
    }
    return $out;
}

/** Fetch one UniProtKB entry as FASTA from a FIXED host; redirects refused. */
function fetch_uniprot(string $acc): string {
    $acc  = strtoupper(trim($acc));
    $core = '(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})';
    if (!preg_match('/^' . $core . '(?:-[0-9]{1,3})?$/', $acc)) {
        if (preg_match('/^[A-Z0-9]{1,11}_[A-Z0-9]{1,5}$/', $acc)) {
            throw new RuntimeException("'$acc' is a UniProt entry name. Please use the accession instead (for example P37840 rather than SYUA_HUMAN).");
        }
        throw new RuntimeException("'" . htmlspecialchars($acc, ENT_QUOTES) . "' is not a valid UniProt accession. Accessions look like P37840, Q8N158 or A0A0B4J2F0.");
    }
    if (!function_exists('curl_init')) {
        throw new RuntimeException('This server cannot fetch sequences by accession. Please paste the sequence instead.');
    }
    $ch = curl_init('https://rest.uniprot.org/uniprotkb/' . $acc . '.fasta');
    curl_setopt_array($ch, [
        CURLOPT_RETURNTRANSFER   => true,
        CURLOPT_FOLLOWLOCATION   => false,
        CURLOPT_CONNECTTIMEOUT   => 10,
        CURLOPT_TIMEOUT          => 25,
        CURLOPT_USERAGENT        => 'CHAMP/1.0 (+https://proteus.cmm.uga.edu/champ)',
        CURLOPT_NOPROGRESS       => false,
        CURLOPT_PROGRESSFUNCTION => fn($res, $dlTotal, $dlNow) => ($dlNow > MAX_UPLOAD || $dlTotal > MAX_UPLOAD) ? 1 : 0,
    ]);
    $body = curl_exec($ch);
    $http = (int)curl_getinfo($ch, CURLINFO_RESPONSE_CODE);
    $cerr = curl_errno($ch);
    // NO curl_close(): since PHP 8.0 the handle is an object freed by GC, and in
    // PHP 8.5 calling it emits a Deprecated notice. That notice is OUTPUT, which
    // lands before the 303 `Location:` header below and turns a successful fetch
    // into "headers already sent" — the whole request dies with a blank page.
    unset($ch);

    if ($cerr === CURLE_ABORTED_BY_CALLBACK) throw new RuntimeException("UniProt entry $acc is unexpectedly large. Please paste the sequence instead.");
    if ($body === false || $cerr !== 0)      throw new RuntimeException('UniProt could not be reached just now. Please try again, or paste the sequence.');
    if ($http === 404 || ($http === 200 && trim((string)$body) === '')) throw new RuntimeException("UniProt has no entry with accession $acc.");
    if ($http !== 200)                        throw new RuntimeException("UniProt returned HTTP $http for $acc.");
    return (string)$body;
}

/** Run the core. No shell: proc_open() with an argument array, JSON on stdin. */
function run_core(array $request): array {
    return run_json_core([PYTHON, CORE], $request, CORE_TIMEOUT);
}

/** Run the construct-panel core. Same contract, longer leash. */
function run_panel_core(array $request): array {
    return run_json_core([PYTHON, PANEL_CORE], $request, PANEL_CORE_TIMEOUT);
}

function run_json_core(array $argv, array $request, int $timeout): array {
    $desc  = [0 => ['pipe', 'r'], 1 => ['pipe', 'w'], 2 => ['pipe', 'w']];
    $cwd   = is_dir(JOBS_BASE) ? JOBS_BASE : sys_get_temp_dir();
    $proc  = proc_open($argv, $desc, $pipes, $cwd, ['LC_ALL' => 'C.UTF-8']);
    if (!is_resource($proc)) throw new RuntimeException('The analysis engine could not be started.');

    // A construct panel can be a couple of megabytes of JSON, which is more
    // than a pipe buffer holds, so the write is looped rather than assumed.
    // The core reads stdin to EOF before it computes anything, so it drains.
    $payload = json_encode($request);
    for ($off = 0; $off < strlen($payload);) {
        $w = fwrite($pipes[0], substr($payload, $off, 65536));
        if ($w === false || $w === 0) break;
        $off += $w;
    }
    fclose($pipes[0]);
    stream_set_blocking($pipes[1], false);
    stream_set_blocking($pipes[2], false);

    $out = $err = '';
    $deadline = microtime(true) + $timeout;
    $open = [1 => $pipes[1], 2 => $pipes[2]];
    while ($open && microtime(true) < $deadline) {
        $read = array_values($open); $w = $e = null;
        if (stream_select($read, $w, $e, 1) === false) break;
        foreach ($read as $stream) {
            $chunk = fread($stream, 65536);
            if ($chunk === '' && feof($stream)) {
                foreach ($open as $k => $s) if ($s === $stream) unset($open[$k]);
                continue;
            }
            if ($stream === $pipes[1]) $out .= $chunk; else $err .= $chunk;
        }
    }
    $timedOut = (bool)$open;
    if ($timedOut) proc_terminate($proc, 9);
    foreach ($pipes as $p) if (is_resource($p)) fclose($p);
    $rc = proc_close($proc);

    if ($timedOut) throw new RuntimeException('The analysis timed out. Please try a shorter sequence, or a smaller construct panel.');
    $data = json_decode($out, true);
    if (!is_array($data)) {
        error_log('champ: core ' . $argv[1] . ' rc=' . $rc . ' stderr=' . substr($err, 0, 500));
        throw new RuntimeException('The analysis engine did not return a usable result.');
    }
    if (isset($data['error'])) throw new RuntimeException((string)$data['error']);
    return $data;
}

/**
 * Best-effort run of the OPTIONAL evolutionary core. Unlike run_core(), this
 * NEVER throws: a missing interpreter, a missing champ_evolutionary.py, a
 * timeout, or a coverage miss are all just "this track is not available", not a
 * failure of the main analysis. The three primary tracks (amyloid/v2/cham) must
 * always be served even if this one cannot be.
 */
function run_evo_core(string $sequence): array {
    try {
        $desc = [0 => ['pipe', 'r'], 1 => ['pipe', 'w'], 2 => ['pipe', 'w']];
        $cwd  = is_dir(JOBS_BASE) ? JOBS_BASE : sys_get_temp_dir();
        $proc = @proc_open([EVO_PYTHON, EVO_CORE], $desc, $pipes, $cwd, ['LC_ALL' => 'C.UTF-8']);
        if (!is_resource($proc)) return ['available' => false];

        fwrite($pipes[0], json_encode(['sequence' => $sequence]));
        fclose($pipes[0]);
        stream_set_blocking($pipes[1], false);
        stream_set_blocking($pipes[2], false);

        $out = $err = '';
        $deadline = microtime(true) + EVO_CORE_TIMEOUT;
        $open = [1 => $pipes[1], 2 => $pipes[2]];
        while ($open && microtime(true) < $deadline) {
            $read = array_values($open); $w = $e = null;
            if (stream_select($read, $w, $e, 1) === false) break;
            foreach ($read as $stream) {
                $chunk = fread($stream, 65536);
                if ($chunk === '' && feof($stream)) {
                    foreach ($open as $k => $s) if ($s === $stream) unset($open[$k]);
                    continue;
                }
                if ($stream === $pipes[1]) $out .= $chunk; else $err .= $chunk;
            }
        }
        if ($open) proc_terminate($proc, 9);
        foreach ($pipes as $p) if (is_resource($p)) fclose($p);
        proc_close($proc);

        $data = json_decode($out, true);
        if (!is_array($data) || isset($data['error']) || empty($data['available'])) {
            if ($err !== '') error_log('champ evolutionary track: ' . substr($err, 0, 500));
            return ['available' => false];
        }
        return $data;
    } catch (Throwable $e) {
        error_log('champ evolutionary track threw: ' . $e->getMessage());
        return ['available' => false];
    }
}

/* ------------------------------------------------------ construct panels */

/** One record out of a stored panel's input.fasta, already normalised on the
    way in, so nothing needs re-validating here. */
function panel_record(string $dir, int $i): ?array {
    if ($i < 0) return null;
    $raw = @file_get_contents("$dir/input.fasta");
    if ($raw === false) return null;
    $recs = split_fasta($raw);
    if (!isset($recs[$i])) return null;
    return [
        'label' => (string)($recs[$i]['header'] ?? ''),
        'seq'   => strtoupper(preg_replace('/\s+/', '', $recs[$i]['body'])),
    ];
}

/**
 * Full single-sequence result for ONE record of a panel, by re-running the core.
 *
 * Deliberately recomputed rather than stored. The core costs about 6 ms for a
 * 500-residue sequence and is deterministic, whereas storing every construct's
 * four profiles and five channels would cost tens of megabytes per panel to
 * serve the handful of rows anyone actually opens. The panel file keeps only
 * what the panel view itself needs, which is the sparse difference against the
 * reference.
 */
function panel_single(array $panel, string $dir, int $i): array {
    $rec = panel_record($dir, $i);
    if ($rec === null || $rec['seq'] === '') {
        throw new RuntimeException('That construct is not part of this panel.');
    }
    $d = run_core(['sequence' => $rec['seq'], 'window' => (int)$panel['window']]);
    $d['label']  = $rec['label'];
    $d['source'] = 'panel';
    $d['acc']    = '';
    $d['at']     = (string)($panel['at'] ?? date('c'));
    // The evolutionary track is not run on a panel, so every record carries the
    // same "not available" shape the single-sequence page already knows how to
    // render, rather than a missing key.
    $d['evolutionary_available']     = false;
    $d['evolutionary_score']         = array_fill(0, strlen($rec['seq']), null);
    $d['evolutionary_regions']       = [];
    $d['evolutionary_threshold']     = null;
    $d['peptide_evolutionary_score'] = null;
    $d['panel_index'] = $i;
    return $d;
}

/** Verdict vocabulary, in one place: the table, the chart and the CSV all read
    from here so a wording change cannot land in two of the three. */
const VERDICTS = [
    'unchanged'   => ['label' => 'No change',        'tone' => 'ok',   'why' => 'no segment call moved and no score moved by the reporting threshold'],
    'score_shift' => ['label' => 'Score shifted',    'tone' => 'warn', 'why' => 'the profile moved but every segment call is the same'],
    'shifted'     => ['label' => 'Boundary moved',   'tone' => 'warn', 'why' => 'the same segments are called, with different edges'],
    'gained'      => ['label' => 'Segment gained',   'tone' => 'up',   'why' => 'a segment is called here that the reference does not have'],
    'lost'        => ['label' => 'Segment lost',     'tone' => 'down', 'why' => 'a reference segment is not called in this construct'],
    'changed'     => ['label' => 'Gained and lost',  'tone' => 'down', 'why' => 'segments both appeared and disappeared'],
    'crossed'     => ['label' => 'Crossed threshold','tone' => 'up',   'why' => 'the whole-peptide score moved across the threshold'],
    'unavailable' => ['label' => 'Not applicable',   'tone' => 'na',   'why' => 'this track cannot be read at this length'],
];

/** Panel summary CSV: one row per record, the reference first. */
function panel_summary_csv(array $p): string {
    $head = ['index', 'name', 'length', 'role', 'identity_pct', 'coverage_pct',
             'differences', 'substitutions', 'residues_deleted', 'residues_inserted', 'comparable'];
    foreach (PANEL_TRACKS as $k) {
        $head[] = $k . '_verdict';
        $head[] = $k . '_max_abs_delta';
        $head[] = $k . '_max_delta_pos';
        $head[] = $k . '_segments';
        $head[] = $k . '_gained';
        $head[] = $k . '_lost';
        $head[] = $k . '_boundary_moved';
        $head[] = $k . '_outside_construct';
    }
    $rows = [$head];

    $wtRow = [0, $p['wt']['name'], $p['wt']['n'], 'reference', '100.0', '100.0',
              'reference', 0, 0, 0, 'yes'];
    foreach (PANEL_TRACKS as $k) {
        $t = $p['wt']['tracks'][$k] ?? [];
        $wtRow[] = ($t['policy'] ?? '') === 'calls' ? 'reference' : (string)($t['policy'] ?? '');
        $wtRow[] = '0'; $wtRow[] = '';
        $wtRow[] = ($t['policy'] ?? '') === 'calls' ? count($t['segments'] ?? []) : '';
        $wtRow[] = ''; $wtRow[] = ''; $wtRow[] = ''; $wtRow[] = '';
    }
    $rows[] = $wtRow;

    foreach ($p['variants'] as $v) {
        $r = [$v['i'], $v['name'], $v['n'], 'construct',
              isset($v['identity']) ? number_format(100 * $v['identity'], 1) : '',
              isset($v['coverage']) ? number_format(100 * $v['coverage'], 1) : '',
              $v['diff_label'] ?? '', $v['n_sub'] ?? '', $v['n_del'] ?? '', $v['n_ins'] ?? '',
              empty($v['comparable']) ? 'no: ' . ($v['reason'] ?? '') : 'yes'];
        foreach (PANEL_TRACKS as $k) {
            $t = $v['tracks'][$k] ?? null;
            if (!$t) { $r = array_merge($r, ['', '', '', '', '', '', '', '']); continue; }
            $r[] = $t['verdict'];
            $r[] = number_format((float)$t['max_abs_delta'], 4);
            $r[] = $t['max_delta_pos'] ?? '';
            $r[] = $t['n_var_segments'] ?? '';
            $r[] = isset($t['gained']) ? count($t['gained']) : '';
            $r[] = isset($t['lost']) ? count($t['lost']) : '';
            $r[] = isset($t['shifted']) ? count($t['shifted']) : '';
            $r[] = isset($t['outside']) ? count($t['outside']) : '';
        }
        $rows[] = $r;
    }
    $out = '';
    foreach ($rows as $r) {
        $out .= implode(',', array_map(function ($c) {
            $c = (string)$c;
            return preg_match('/[",\r\n]/', $c) ? '"' . str_replace('"', '""', $c) . '"' : $c;
        }, $r)) . "\n";
    }
    return $out;
}

/**
 * Difference matrix for one track: reference positions down, constructs across.
 *
 * An empty cell means the construct does not have that residue at all, which is
 * a different statement from a zero, and the two must not be conflated: a
 * deleted region has no score to compare, while a zero says the score is
 * identical. Written straight to the output stream because at 1000 constructs
 * the matrix is a few megabytes and there is no reason to hold it in memory.
 */
function panel_delta_matrix(array $p, string $track): void {
    $n   = (int)$p['wt']['n'];
    $wtT = $p['wt']['tracks'][$track];
    $cols = [];
    foreach ($p['variants'] as $v) {
        if (empty($v['comparable']) || !isset($v['tracks'][$track])) continue;
        $t = $v['tracks'][$track];
        $sparse = [];
        foreach ($t['delta']['pos'] as $x => $pos) $sparse[$pos] = $t['delta']['val'][$x];
        $gap = [];
        foreach (($v['deleted'] ?? []) as $r) for ($i = $r[0]; $i <= $r[1]; $i++) $gap[$i] = true;
        $cols[] = ['name' => $v['name'], 'd' => $sparse, 'gap' => $gap];
    }
    $esc = function ($c) {
        $c = (string)$c;
        return preg_match('/[",\r\n]/', $c) ? '"' . str_replace('"', '""', $c) . '"' : $c;
    };
    $line = ['position', 'wt_residue', 'wt_' . $track . '_score'];
    foreach ($cols as $c) $line[] = $esc($c['name']);
    echo implode(',', $line) . "\n";
    for ($i = 1; $i <= $n; $i++) {
        $line = [$i, $p['wt']['sequence'][$i - 1], $wtT['score'][$i - 1]];
        foreach ($cols as $c) {
            $line[] = isset($c['gap'][$i]) ? '' : ($c['d'][$i] ?? 0);
        }
        echo implode(',', $line) . "\n";
    }
}

/**
 * Per-residue CSV across every track.
 *
 * Three columns per track so nothing is hidden by the length filter:
 *   <track>_score      the RAW per-residue profile, exactly as the core emitted it
 *   <track>_segment    1 = inside a region that survived the length filter
 *   <track>_short_run  1 = above threshold but in a run shorter than the window
 */
function result_csv(array $d): string {
    $filt = filtered_tracks($d);
    $n    = (int)$d['n'];

    $cols = ['residue', 'amino_acid'];
    foreach (TRACKS as $k => $t) {
        $cols[] = $k . '_score'; $cols[] = $k . '_segment'; $cols[] = $k . '_short_run';
    }
    foreach (array_keys($d['channels'] ?? []) as $c) $cols[] = 'channel_' . $c;
    $csv = "# CHAMP: regions shorter than " . $filt[array_key_first($filt)]['min_len']
         . " residues (the smoothing window) are reported as short_run, not segment\n";
    $csv .= implode(',', $cols) . "\n";

    $mask = [];
    foreach (TRACKS as $k => $t) {
        foreach (['kept', 'dropped'] as $which) {
            $m = array_fill(0, $n, 0);
            foreach ($filt[$k][$which] as $r) {
                for ($i = (int)$r[0] - 1; $i <= (int)$r[1] - 1; $i++) if ($i >= 0 && $i < $n) $m[$i] = 1;
            }
            $mask[$k][$which] = $m;
        }
    }
    for ($i = 0; $i < $n; $i++) {
        $row = [$i + 1, $d['sequence'][$i]];
        foreach (TRACKS as $k => $t) {
            $v = $d[$t['score']][$i] ?? '';
            $row[] = $v === '' ? '' : number_format((float)$v, 4, '.', '');
            $row[] = $mask[$k]['kept'][$i];
            $row[] = $mask[$k]['dropped'][$i];
        }
        foreach (($d['channels'] ?? []) as $c => $vals) $row[] = number_format((float)$vals[$i], 3, '.', '');
        $csv .= implode(',', $row) . "\n";
    }
    return $csv;
}

/* ---------------------------------------------------------------- routing */

$error = null; $data = null; $jobId = '';
$form  = ['source' => 'paste', 'seq' => '', 'acc' => '', 'window' => 5];

$panel = null; $panelSeq = null;

// ---- downloads ----
if (isset($_GET['dl'], $_GET['job'])) {
    $dir  = job_dir((string)$_GET['job']);
    $stem = 'champ_' . substr((string)$_GET['job'], 0, 8);
    $d    = null;

    // A panel job has no result.json. Its own downloads are served here; the
    // per-construct CSV and JSON fall through to the single-sequence writers
    // below with a freshly recomputed result, so there is one implementation of
    // each format rather than two that can drift.
    $praw = $dir ? @file_get_contents("$dir/panel.json") : false;
    $p    = $praw ? json_decode($praw, true) : null;
    if (is_array($p)) {
        header('X-Content-Type-Options: nosniff');
        switch ((string)$_GET['dl']) {
            case 'aln':
                $aln = @file_get_contents("$dir/alignment.fasta");
                if ($aln === false) { http_response_code(404); exit('Not found'); }
                header('Content-Type: text/plain; charset=utf-8');
                header('Content-Disposition: attachment; filename="' . $stem . '_alignment.fasta"');
                echo $aln;
                exit;
            case 'panel':
                header('Content-Type: application/json');
                header('Content-Disposition: attachment; filename="' . $stem . '_panel.json"');
                echo $praw;
                exit;
            case 'summary':
                header('Content-Type: text/csv');
                header('Content-Disposition: attachment; filename="' . $stem . '_panel_summary.csv"');
                echo panel_summary_csv($p);
                exit;
            case 'delta':
                $tk = (string)($_GET['track'] ?? '');
                if (!in_array($tk, PANEL_TRACKS, true)) { http_response_code(404); exit('Not found'); }
                header('Content-Type: text/csv');
                header('Content-Disposition: attachment; filename="' . $stem . '_delta_' . $tk . '.csv"');
                panel_delta_matrix($p, $tk);
                exit;
            case 'csv':
            case 'json':
                if (!isset($_GET['seq']) || !ctype_digit((string)$_GET['seq'])) {
                    http_response_code(404); exit('Not found');
                }
                try { $d = panel_single($p, $dir, (int)$_GET['seq']); }
                catch (Throwable $e) { http_response_code(404); exit('Not found'); }
                $stem .= '_' . (int)$_GET['seq'];
                break;
            default:
                http_response_code(404); exit('Not found');
        }
    }

    if ($d === null) {
        $raw = $dir ? @file_get_contents("$dir/result.json") : false;
        $d   = $raw ? json_decode($raw, true) : null;
        if (!is_array($d)) { http_response_code(404); exit('Not found'); }
        header('X-Content-Type-Options: nosniff');
    }
    if ($_GET['dl'] === 'json') {
        header('Content-Type: application/json');
        header('Content-Disposition: attachment; filename="' . $stem . '.json"');
        // The core's own keys are passed through untouched (raw per-residue
        // profiles and raw regions). The length filter is added ALONGSIDE them as
        // explicit metadata, so a consumer can see both what was called and what
        // was set aside, and can re-derive either.
        $filt = filtered_tracks($d);
        $d['champ_region_filter'] = [
            'min_region_len'  => $filt[array_key_first($filt)]['min_len'],
            'rule'            => 'max(window, CHAMP_MIN_REGION_LEN); runs shorter than this are short_run, not segments',
            'applied_in'      => 'web layer only; chamfinder_v2.py output is unmodified',
            'tracks'          => array_map(fn($f) => ['segments' => $f['kept'], 'short_runs' => $f['dropped']], $filt),
        ];
        // Applicability is metadata too, for the same reason: a consumer must be
        // able to see that a track was withheld and why, rather than finding a
        // raw score in the profile and assuming it was endorsed.
        $applic = [];
        foreach (TRACKS as $k => $t) {
            $u = track_unavailable($k, $d);
            $po = $u === null ? track_profile_only($k, $d) : null;
            if ($u !== null) {
                $applic[$k] = ['applicable' => false, 'status' => $u['head'],
                               'reason' => $u['why']];
            } elseif ($po !== null) {
                // Ranked, not called: ship the ranking, since that is the only
                // reading of this track the evidence supports at this length.
                $applic[$k] = ['applicable' => true, 'thresholded' => false,
                               'status' => $po['head'], 'reason' => $po['why'],
                               'ranked_peaks' => top_peaks($d[$t['score']] ?? [], (int)$d['window'], 5),
                               'ranked_peaks_rule' => 'highest points of THIS protein\'s own profile, '
                                   . 'one smoothing window each, best first; leads, not segment calls'];
            } else {
                $applic[$k] = ['applicable' => true, 'thresholded' => true];
            }
        }
        $d['champ_track_applicability'] = [
            'peptide_mode'      => peptide_mode($d),
            'peptide_mode_rule' => 'n < max(CHAMP_V2_MIN_LEN, 2 * max(window, CHAMP_MIN_REGION_LEN)); below this the input is scored as one peptide (peptide_*_score = max of the profile) rather than searched for segments',
            'v2_min_len' => V2_MIN_LEN,
            'rule'       => 'the prion-aware track is fitted on full-length proteins and is withheld below CHAMP_V2_MIN_LEN residues; its raw score is still present above',
            'applied_in' => 'web layer only, chamfinder_v2.py output is unmodified',
            'tracks'     => $applic,
        ];
        echo json_encode($d, JSON_UNESCAPED_SLASHES);
    } else {
        header('Content-Type: text/csv');
        header('Content-Disposition: attachment; filename="' . $stem . '.csv"');
        echo result_csv($d);
    }
    exit;
}

// ---- submit ----
if ($_SERVER['REQUEST_METHOD'] === 'POST') {
    try {
        $form['source'] = in_array($_POST['source'] ?? '', ['paste', 'file', 'uniprot'], true) ? $_POST['source'] : 'paste';
        $form['seq']    = (string)($_POST['seq'] ?? '');
        $form['acc']    = trim((string)($_POST['acc'] ?? ''));

        // Compared as a string so trailing junk is rejected rather than coerced.
        $windowRaw = (string)($_POST['window'] ?? '');
        if (!in_array($windowRaw, array_map('strval', WINDOWS), true)) {
            throw new RuntimeException('Window size must be 3, 5 or 7 residues.');
        }
        $window = (int)$windowRaw;
        $form['window'] = $window;

        $label = null;
        $panelRaw = null;
        $panelFile = '';
        switch ($form['source']) {
            case 'file':
                if (!isset($_FILES['fasta']) || $_FILES['fasta']['error'] !== UPLOAD_ERR_OK) {
                    throw new RuntimeException('Please choose a sequence file to upload.');
                }
                if ($_FILES['fasta']['size'] <= 0 || $_FILES['fasta']['size'] > MAX_UPLOAD) {
                    throw new RuntimeException('The sequence file must be between 1 byte and 2 MB.');
                }
                $ext = strtolower(pathinfo($_FILES['fasta']['name'], PATHINFO_EXTENSION));
                if (!in_array($ext, ['fasta', 'fa', 'faa', 'fas', 'seq', 'txt'], true)) {
                    throw new RuntimeException('Only .fasta, .fa, .faa, .fas, .seq or .txt files are accepted.');
                }
                $raw = file_get_contents($_FILES['fasta']['tmp_name']);
                if ($raw === false) throw new RuntimeException('The uploaded file could not be read.');
                // Two records or more is a construct panel, not an error. One is
                // the ordinary single-sequence run, unchanged.
                if (count(split_fasta($raw)) > 1) {
                    $panelRaw  = $raw;
                    $panelFile = clip_utf8(basename($_FILES['fasta']['name']), 120);
                    break;
                }
                $sequence = parse_sequence($raw, $label);
                if ($label === null) $label = clip_utf8(basename($_FILES['fasta']['name']), 120);
                break;

            case 'uniprot':
                if ($form['acc'] === '') throw new RuntimeException('Please enter a UniProt accession.');
                $sequence = parse_sequence(fetch_uniprot($form['acc']), $label);
                break;

            default:
                if (trim($form['seq']) === '') throw new RuntimeException('Please paste a protein sequence.');
                $sequence = parse_sequence($form['seq'], $label);
        }

        /* ---------------- construct panel: many records, one reference ----- */
        if ($panelRaw !== null) {
            $parsed = parse_records($panelRaw);
            if (count($parsed['records']) < 2) {
                $why = $parsed['skipped'] ? ' ' . $parsed['skipped'][0]['reason'] : '';
                throw new RuntimeException('Only ' . count($parsed['records']) . ' record in that file could be used, '
                    . 'so there is nothing to compare against the reference.' . $why);
            }
            $wt = $parsed['records'][0];
            if (strlen($wt['seq']) < max(MIN_LEN, $window)) {
                throw new RuntimeException('The reference sequence is only ' . strlen($wt['seq'])
                    . ' residues long; it must be at least ' . $window . ' to fill a ' . $window . '-residue window.');
            }

            $jobId  = bin2hex(random_bytes(16));
            $jobdir = JOBS_BASE . '/' . $jobId;
            if (!is_dir(JOBS_BASE)) @mkdir(JOBS_BASE, 0750, true);
            if (!mkdir($jobdir, 0750) || !is_dir($jobdir)) {
                throw new RuntimeException('Could not create a job directory.');
            }
            // The NORMALISED records are what gets stored, because they are what
            // was analysed. The per-construct detail pages re-run the core from
            // this file rather than from stored profiles, so it is the panel's
            // source of truth and not merely a copy of the upload.
            $fasta = '';
            foreach ($parsed['records'] as $r) {
                $fasta .= '>' . $r['label'] . "\n" . chunk_split($r['seq'], 60, "\n");
            }
            @file_put_contents("$jobdir/input.fasta", $fasta);

            $title = clip_utf8($wt['label'], 40) . ' · ' . (count($parsed['records']) - 1)
                   . ' constructs · window ' . $window;
            record_user_job('champ', $jobId, $title, '/champ?job=' . $jobId);
            if (function_exists('session_write_close')) @session_write_close();

            // Which tracks may be READ as calls is the web layer's decision, made
            // here on the REFERENCE and passed in, so the panel core never has to
            // re-derive policy that lives in this file. See champ_panel.py.
            $probe  = ['n' => strlen($wt['seq']), 'window' => $window, 'evolutionary_available' => false];
            $policy = [];
            foreach (PANEL_TRACKS as $k) {
                $policy[$k] = track_unavailable($k, $probe) ? 'unavailable'
                            : (track_profile_only($k, $probe) ? 'profile_only' : 'calls');
            }

            $panelResult = run_panel_core([
                'records'        => array_map(fn($r) => ['name' => $r['label'], 'seq' => $r['seq']], $parsed['records']),
                'window'         => $window,
                'min_region_len' => min_region_len($window),
                'v2_min_len'     => V2_MIN_LEN,
                'epsilon'        => PANEL_EPSILON,
                'min_identity'   => PANEL_MIN_IDENTITY,
                'peptide_mode'   => peptide_mode($probe),
                'track_policy'   => $policy,
                // The core keeps its own copies of these as a standalone-use
                // fallback. Passing them makes THIS file the single place that
                // decides how big a panel may be; without it the two sets of
                // constants drift and the lower one silently wins.
                'max_records'    => PANEL_MAX_RECORDS,
                'max_total'      => PANEL_MAX_TOTAL,
                'max_wt_len'     => PANEL_MAX_WT_LEN,
                'alignment_out'  => "$jobdir/alignment.fasta",
            ]);
            $panelResult['skipped'] = $parsed['skipped'];
            $panelResult['file']    = $panelFile;
            $panelResult['at']      = date('c');
            @file_put_contents("$jobdir/panel.json", json_encode($panelResult, JSON_UNESCAPED_SLASHES));
            update_user_job_status('champ', $jobId, 'completed', '/champ?job=' . $jobId);

            header('Location: ?job=' . $jobId, true, 303);
            exit;
        }

        if (strlen($sequence) < max(MIN_LEN, $window)) {
            throw new RuntimeException('The sequence is only ' . strlen($sequence) . ' residues long; it must be at least ' . $window . ' to fill a ' . $window . '-residue window.');
        }

        // ---- CSPRNG job dir, 0750, outside the document root ----
        $jobId  = bin2hex(random_bytes(16));
        $jobdir = JOBS_BASE . '/' . $jobId;
        if (!is_dir(JOBS_BASE)) @mkdir(JOBS_BASE, 0750, true);
        if (!mkdir($jobdir, 0750) || !is_dir($jobdir)) {
            throw new RuntimeException('Could not create a job directory.');
        }
        @file_put_contents("$jobdir/input.fasta",
            '>' . ($label ?? 'submitted sequence') . "\n" . chunk_split($sequence, 60, "\n"));

        $title = ($label !== null && $label !== '' ? clip_utf8($label, 60) . ' · ' : '')
               . strlen($sequence) . ' aa · window ' . $window;
        record_user_job('champ', $jobId, $title, '/champ?job=' . $jobId);
        if (function_exists('session_write_close')) @session_write_close();

        $data = run_core(['sequence' => $sequence, 'window' => $window]);
        $data['label']  = $label;
        $data['source'] = $form['source'];
        $data['acc']    = $form['source'] === 'uniprot' ? strtoupper($form['acc']) : '';
        $data['at']     = date('c');

        // OPTIONAL fourth track. Always sets these keys (never leaves them
        // unset) so filtered_tracks()/result_csv()/the chart embed can treat it
        // exactly like the other three without a special case in every loop —
        // an unavailable result just carries null scores and no regions.
        $evo = run_evo_core($sequence);
        $data['evolutionary_available'] = !empty($evo['available']);
        if ($data['evolutionary_available']) {
            $data['evolutionary_score']         = $evo['evolutionary_score'];
            $data['evolutionary_regions']       = $evo['evolutionary_regions'];
            $data['evolutionary_threshold']     = $evo['evolutionary_threshold'];
            $data['peptide_evolutionary_score'] = $evo['peptide_evolutionary_score'];
            $data['evolutionary_profile_db']    = $evo['profile_db'] ?? 'UniRef50 (MMseqs2)';
            $data['channels'] = array_merge($data['channels'] ?? [], $evo['channels'] ?? []);
        } else {
            $data['evolutionary_score']         = array_fill(0, strlen($sequence), null);
            $data['evolutionary_regions']       = [];
            $data['evolutionary_threshold']     = null;
            $data['peptide_evolutionary_score'] = null;
        }

        @file_put_contents("$jobdir/result.json", json_encode($data));
        update_user_job_status('champ', $jobId, 'completed', '/champ?job=' . $jobId);

        header('Location: ?job=' . $jobId, true, 303);
        exit;
    } catch (Throwable $e) {
        if ($jobId !== '') update_user_job_status('champ', $jobId, 'failed');
        $error = $e->getMessage();
        $jobId = '';
    }
}

// ---- display a stored job ----
if ($data === null && isset($_GET['job'])) {
    $jobId = (string)$_GET['job'];
    $dir   = job_dir($jobId);

    // A panel job renders either the panel itself or, with ?seq=, one of its
    // constructs through the ordinary single-sequence report.
    $praw = $dir ? @file_get_contents("$dir/panel.json") : false;
    $pd   = $praw ? json_decode($praw, true) : null;
    if (is_array($pd)) {
        $panel = $pd;
        $form['window'] = (int)$pd['window'];
        if (isset($_GET['seq']) && ctype_digit((string)$_GET['seq'])) {
            try {
                $panelSeq = (int)$_GET['seq'];
                $data = panel_single($pd, $dir, $panelSeq);
            } catch (Throwable $e) {
                $panelSeq = null;
                $error = $e->getMessage();
            }
        }
    }

    $raw   = ($dir && $panel === null) ? @file_get_contents("$dir/result.json") : false;
    $d     = $raw ? json_decode($raw, true) : null;
    if (is_array($d)) {
        // Jobs stored before the evolutionary track existed carry none of these
        // keys; treat them the same as "not available" rather than erroring.
        if (!isset($d['evolutionary_available'])) {
            $d['evolutionary_available'] = false;
            $d['evolutionary_score']     = array_fill(0, (int)$d['n'], null);
            $d['evolutionary_regions']   = [];
            $d['evolutionary_threshold'] = null;
        }
        $data = $d; $form['window'] = (int)$d['window'];
    }
    elseif ($panel === null) {
        $error = 'That result is no longer available. Results are kept for 7 days.'; $jobId = '';
    }
}

$h = fn($s) => htmlspecialchars((string)$s, ENT_QUOTES, 'UTF-8');
?>
<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>CHAMP: CHameleon · Amyloid · Misfolding · Prion</title>
<!-- PROTEUS LOCAL DELTA: site-wide favicon, same as evomut.php. Root-absolute,
     because /champ has no trailing slash and a relative href would resolve
     against the parent. -->
<link rel="icon" href="/favicon.ico" sizes="any" />
<link rel="icon" type="image/png" sizes="32x32" href="/favicon-32x32.png" />
<link rel="apple-touch-icon" href="/apple-touch-icon.png" />
<!-- PROTEUS LOCAL DELTA from upstream CHAMP: Chart.js is served from this host
     instead of cdnjs. The vendored chart.umd.min.js is byte-identical to the
     cdnjs file (its SHA-512 was checked against the integrity= value upstream
     ships before installing), so this is the same code, just not fetched from a
     third party. Two reasons: a CDN fetch tells Cloudflare the IP of everyone who
     views a result, and if cdnjs is unreachable the browser drops the script
     SILENTLY, leaving an empty plot with no error anywhere in the page. Serving
     it locally makes that failure mode impossible. /chamfinder is likewise
     CDN-free. integrity/crossorigin are dropped: they are meaningless same-origin.
     Re-apply this change after any upstream update of champ.php.
     The src MUST be root-absolute. The canonical URL is /champ with NO trailing
     slash, so a relative "chart.umd.min.js" resolves against the parent and
     requests /chart.umd.min.js, which 404s and leaves the plot silently empty --
     the exact failure this change was made to prevent. -->
<script src="/champ/chart.umd.min.js"></script>
<style>
 /* PROTEUS house style: same variables, font, shell and card geometry as
    chamfinder.php, so the two tools read as one product family. */
 :root{--pt-navy:#0b2a4a;--pt-blue:#1565a0;--pt-cyan:#2bb6d9;--pt-cyan-light:#5fd0e8;
       --pt-ink:#0f2c43;--pt-muted:#5a7184;--pt-line:#e3ebf2;--pt-soft:#fbfdff}
 *{box-sizing:border-box;margin:0;padding:0}
 html,body{background:#f6fafd}
 body{font-family:'Inter',system-ui,-apple-system,sans-serif;-webkit-font-smoothing:antialiased;color:var(--pt-ink)}
 a{text-decoration:none;color:var(--pt-blue)}

 /* PROTEUS LOCAL DELTA: site-standard header and footer chrome, copied from
    evomut.php so CHAMP carries the same masthead, nav and footer grid as the
    rest of the portal instead of its own reduced variant. Keep these rules in
    sync with evomut.php if the site chrome is ever restyled. */
 header.pt-header{position:sticky;top:0;z-index:50;background:var(--pt-navy);border-bottom:1px solid rgba(255,255,255,.10);width:100%}
 .pt-nav{max-width:1120px;margin:0 auto;padding:0 24px;height:66px;display:flex;align-items:center;justify-content:space-between}
 .pt-brand{display:flex;align-items:center;gap:10px;flex-shrink:0}
 .pt-brand img{height:40px;width:auto;filter:brightness(0) invert(1)}
 .pt-tool{color:#fff;font-weight:600;font-size:16px;letter-spacing:.3px;padding-left:12px;border-left:1px solid rgba(255,255,255,.22)}
 .pt-links{display:flex;align-items:center;gap:28px}
 .pt-links a{font-size:14.5px;font-weight:500;color:#cfe0ee;transition:color .15s}
 .pt-links a:hover{color:var(--pt-cyan-light)}
 .pt-lab{display:inline-flex;align-items:center;gap:6px;font-size:13.5px;font-weight:500;color:#dbeafe;border:1px solid rgba(255,255,255,.28);background:transparent;padding:7px 14px;border-radius:999px;transition:.15s}
 .pt-lab:hover{border-color:var(--pt-cyan);color:var(--pt-cyan-light)}
 .pt-menu-btn{display:none;background:none;border:none;color:#cfe0ee;font-size:24px;cursor:pointer;line-height:1}
 main{max-width:1120px;margin:0 auto;padding:30px 24px 60px}

 /* Logo left, copy right. The mark is kept out of the dark header, where
    .pt-brand img forces white via a filter and the navy would swallow it. */
 .hero{display:flex;align-items:center;gap:26px}
 .hero-logo{width:132px;height:auto;flex:0 0 auto}
 .hero-text{min-width:0}
 .hero h1{font-size:26px;font-weight:700;margin-bottom:8px}
 .hero p{font-size:15px;color:var(--pt-muted);line-height:1.6;max-width:760px}
 .acro{display:flex;gap:8px;flex-wrap:wrap;margin:14px 0 0}
 .acro span{font-size:12px;font-weight:600;color:var(--pt-muted);background:#fff;border:1px solid var(--pt-line);
            padding:5px 12px;border-radius:999px}
 .acro span b{color:var(--pt-navy)}

 .card{background:#fff;border:1px solid var(--pt-line);border-radius:12px;padding:24px;margin-top:22px;box-shadow:0 1px 2px rgba(15,44,67,.04)}
 .card h2{font-size:16px;font-weight:700;margin-bottom:16px}
 .card h2 small{font-weight:500;color:var(--pt-muted);font-size:13px;margin-left:8px}

 label{font-size:13px;font-weight:600;display:block;margin-bottom:6px}
 textarea,input[type=text],select,input[type=file]{width:100%;padding:11px 12px;border:1px solid #cfdae5;border-radius:8px;
   font-size:14px;background:var(--pt-soft);color:var(--pt-ink);font-family:ui-monospace,'SF Mono',Menlo,Consolas,monospace}
 select{font-family:'Inter',system-ui,sans-serif}
 textarea{min-height:140px;line-height:1.5;resize:vertical}
 textarea:focus,input:focus,select:focus{outline:none;border-color:var(--pt-cyan);box-shadow:0 0 0 3px rgba(43,182,217,.15)}
 .row{display:flex;gap:16px;flex-wrap:wrap;align-items:flex-end}

 .tabs{display:flex;gap:8px;margin-bottom:18px;flex-wrap:wrap}
 .tabs button{font-size:13.5px;font-weight:600;color:var(--pt-muted);border:1px solid #cfdae5;background:var(--pt-soft);
   padding:8px 16px;border-radius:999px;cursor:pointer;transition:.15s}
 .tabs button:hover{border-color:var(--pt-cyan)}
 .tabs button[aria-selected=true]{background:var(--pt-blue);border-color:var(--pt-blue);color:#fff}

 .btn{height:44px;padding:0 30px;font-size:15px;font-weight:600;color:#fff;background:var(--pt-blue);border:0;
   border-radius:8px;cursor:pointer;transition:background .15s;display:inline-flex;align-items:center;justify-content:center}
 .btn:hover{background:var(--pt-navy)}
 .btn.sec{height:38px;padding:0 16px;font-size:13.5px;color:var(--pt-blue);background:#fff;border:1px solid #cfdae5}
 .btn.sec:hover{border-color:var(--pt-cyan);color:var(--pt-navy);background:#fff}
 /* A toggle has to look latched, not just hovered, or there is no way to tell
    from the page which way the table is currently ordered. */
 .btn.sec[aria-pressed="true"]{background:var(--pt-blue);color:#fff;border-color:var(--pt-blue)}
 .btn.sec[aria-pressed="true"]:hover{background:var(--pt-navy);color:#fff;border-color:var(--pt-navy)}
 .sr-only{position:absolute;width:1px;height:1px;padding:0;margin:-1px;overflow:hidden;
   clip:rect(0 0 0 0);white-space:nowrap;border:0}
 .err{background:#fdecec;border:1px solid #f4c4c4;color:#a12020;padding:12px 16px;border-radius:8px;font-size:14px;margin-top:18px}
 .muted{color:var(--pt-muted);font-size:13px}

 /* ---- report layout ---- */
 .verdict{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:0;border:1px solid var(--pt-line);
   border-radius:10px;overflow:hidden;background:#fff}
 .verdict > div{padding:16px 18px;border-right:1px solid var(--pt-line)}
 .verdict > div:last-child{border-right:0}
 .verdict .k{display:flex;align-items:center;gap:7px;font-size:12.5px;font-weight:600;color:var(--pt-muted)}
 .verdict .k i{width:10px;height:10px;border-radius:3px;display:inline-block}
 .verdict b{display:block;font-size:26px;font-weight:700;color:var(--pt-navy);line-height:1.25;margin-top:6px}
 .verdict .sub{font-size:12.5px;color:var(--pt-muted)}
 .verdict .none b{color:#9db8d0}

 .chartwrap{border:1px solid var(--pt-line);border-radius:10px;padding:10px 6px;background:#fff}
 .ribbon{font-family:ui-monospace,'SF Mono',Menlo,Consolas,monospace;font-size:13.5px;line-height:2.35;word-break:break-all;letter-spacing:.6px}
 .ribbon i{font-style:normal;padding:1px 0}

 table{width:100%;border-collapse:collapse;font-size:13.5px}
 th,td{text-align:left;padding:9px 10px;border-bottom:1px solid var(--pt-line)}
 th{font-size:11.5px;text-transform:uppercase;letter-spacing:.5px;color:var(--pt-muted);font-weight:600}
 tbody tr:hover{background:var(--pt-soft)}
 .mono{font-family:ui-monospace,'SF Mono',Menlo,Consolas,monospace}

 /* Construct-panel table virtualisation. At the 10000-record cap the tbody is
    windowed: only the rows near the viewport exist, held in place by a spacer
    row above and below whose height stands in for all the rest. The first two
    rules are load-bearing rather than cosmetic, because the table rules above
    are GLOBAL: `th,td` would draw a stray border across each spacer, and
    `tbody tr:hover` would light up a 19000px block as the cursor crossed it. */
 #ptable tr.vspace td{border:0;padding:0;line-height:0;font-size:0}
 #ptable tr.vspace{pointer-events:none}
 /* The header has to stay put once the table owns its own scroll box. With
    border-collapse the bottom border does not travel with a sticky th, hence
    the inset shadow standing in for it. */
 #ptable thead th{position:sticky;top:0;background:#fff;z-index:1;
   box-shadow:inset 0 -1px 0 var(--pt-line)}
 /* Every row must be exactly one line high or the spacer arithmetic drifts and
    every offset below the wrapped row is wrong. The differences cell is free
    text of unbounded length and is the one that would wrap; the full value stays
    reachable through the cell's title attribute. */
 #ptable td.diff{white-space:nowrap;max-width:24ch;overflow:hidden;text-overflow:ellipsis}

 /* Verdict chip, used by the construct-panel table and comparison note. Colour
    lives on the border and the text rather than in a fill, because a panel table
    is a wall of them and filled badges at that density read as a heat map that
    is competing with the actual heat map above. */
 .chip{display:inline-block;font-size:12px;font-weight:600;line-height:1.5;padding:2px 9px;
   border:1px solid;border-radius:999px;white-space:nowrap;background:#fff}

 /* One row, one column per track, however many TRACKS declares. auto-fit with a
    290px floor could only fit three of the four inside main's 1120px, so the
    fourth wrapped alone and the row read as 3+1 rather than as one set of four.
    A fixed track count instead, stepping down to 2 and then 1 as the viewport
    narrows, because four columns of prose stop being readable well before the
    phone width the rest of the page breaks at. minmax(0,1fr) rather than 1fr: a
    long unbroken token in a blurb would otherwise push its column past its share
    and overflow the card. */
 .legend{display:grid;grid-template-columns:repeat(<?= count(TRACKS) ?>,minmax(0,1fr));gap:14px;align-items:stretch}
 .legend div{border-left:3px solid;padding:4px 0 4px 11px;min-width:0}
 .legend b{display:block;font-size:13.5px;margin-bottom:3px;line-height:1.35}
 .legend span{color:var(--pt-muted);font-size:12.5px;line-height:1.5;hyphens:auto}

 /* Real tab bar: the strip sits ON the panel's top edge and the active tab is
    "cut out" of that edge, so the connection between tab and content is visible
    rather than implied. Pills floating above a panel did not read as tabs, and
    with two of three panels hidden the page looked empty. */
 .ttabs{display:flex;gap:2px;flex-wrap:wrap;border-bottom:2px solid var(--pt-line);margin-bottom:0}
 .ttabs button{position:relative;bottom:-2px;font-size:13.5px;font-weight:600;color:var(--pt-muted);
   background:#f2f7fb;border:1px solid var(--pt-line);border-bottom:2px solid var(--pt-line);
   border-radius:8px 8px 0 0;padding:10px 16px;cursor:pointer;display:flex;align-items:center;gap:7px;transition:.15s}
 .ttabs button:hover{background:#e9f2f9;color:var(--pt-navy)}
 .ttabs button[aria-selected=true]{background:#fff;color:var(--pt-navy);border-bottom-color:#fff}
 .ttabs button i{width:9px;height:9px;border-radius:2px;display:inline-block}
 .ttabs .cnt{font-size:12px;font-weight:700;min-width:20px;text-align:center;padding:1px 6px;border-radius:999px;
   background:var(--pt-line);color:var(--pt-muted)}
 .ttabs button[aria-selected=true] .cnt{background:var(--pt-navy);color:#fff}
 .ttabs button.empty{opacity:.62}
 .ttabs button.empty .cnt{background:#eef3f7}
 .tpanel{border:1px solid var(--pt-line);border-top:0;border-radius:0 0 10px 10px;padding:18px}
 details summary{cursor:pointer;color:var(--pt-blue);font-size:13.5px;font-weight:600}

 /* Collapsed form of the reference card, used only on a result page: there the
    section sits above the numbers the user came for, so it opens closed and is
    reduced to a header row. The summary is styled to read exactly like the
    .card h2 it replaces, so folding does not change the page's heading rhythm.
    list-style:none + ::-webkit-details-marker kills the native triangle; the
    chevron below is drawn instead so it can sit on the right and rotate. */
 details.fold > summary{list-style:none;cursor:pointer;display:flex;align-items:center;justify-content:space-between;gap:12px;color:var(--pt-ink);font-size:16px;font-weight:700}
 details.fold > summary::-webkit-details-marker{display:none}
 details.fold > summary::after{content:"";flex:0 0 auto;width:8px;height:8px;border-right:2px solid var(--pt-muted);border-bottom:2px solid var(--pt-muted);transform:rotate(45deg) translate(-2px,-2px);transition:transform .15s}
 details.fold[open] > summary::after{transform:rotate(-135deg) translate(-2px,-2px)}
 details.fold > summary:hover{color:var(--pt-blue)}
 details.fold > summary:hover::after{border-color:var(--pt-blue)}
 details.fold > summary .hint{font-size:12.5px;font-weight:500;color:var(--pt-muted);margin-left:auto;padding-right:4px}
 details.fold[open] > summary{margin-bottom:16px}
 footer.pt-footer{background:var(--pt-navy);color:#cfe0ee;padding:52px 0 26px;margin-top:44px;width:100%}
 .pt-foot-inner{max-width:1120px;margin:0 auto;padding:0 24px}
 .pt-foot-grid{display:grid;grid-template-columns:1.7fr 1fr 1fr;gap:40px;margin-bottom:36px}
 .pt-foot-brand img{height:32px;margin-bottom:15px;filter:brightness(0) invert(1)}
 .pt-foot-brand p{font-size:13.5px;color:#9db8d0;max-width:380px;line-height:1.65}
 .pt-foot-col h5{font-size:12.5px;font-weight:600;letter-spacing:.1em;text-transform:uppercase;color:#7fa8cc;margin-bottom:15px}
 .pt-foot-col a{display:block;font-size:13.5px;color:#cfe0ee;margin-bottom:10px;transition:color .15s}
 .pt-foot-col a:hover{color:var(--pt-cyan-light)}
 .pt-foot-bottom{border-top:1px solid rgba(255,255,255,.12);padding-top:20px;display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:10px}
 .pt-foot-bottom p{font-size:12.5px;color:#9db8d0;margin:0}
 .pt-foot-bottom a{color:#9db8d0;text-decoration:underline;text-underline-offset:2px}
 .pt-foot-bottom a:hover{color:var(--pt-cyan-light)}

 @media (max-width:1040px){ .legend{grid-template-columns:repeat(2,minmax(0,1fr));gap:16px} }
 @media (max-width:620px){ .legend{grid-template-columns:1fr} }

 @media (max-width:820px){
   .hero{flex-direction:column;align-items:flex-start;gap:14px}
   .hero-logo{width:104px}
   .pt-menu-btn{display:block}
   .pt-links{display:none;position:absolute;top:66px;left:0;right:0;flex-direction:column;align-items:stretch;gap:4px;background:var(--pt-navy);border-bottom:1px solid rgba(255,255,255,.12);padding:14px 24px;box-shadow:0 12px 24px rgba(0,0,0,.25)}
   .pt-links.pt-open{display:flex}
   .pt-links a{padding:9px 2px}
   .pt-lab{align-self:flex-start;margin-top:4px}
   .pt-foot-grid{grid-template-columns:1fr;gap:26px}
   .pt-foot-bottom{flex-direction:column;align-items:flex-start}
 }
</style>
</head>
<body>
<header class="pt-header">
  <div class="pt-nav">
    <div class="pt-brand">
      <a href="/" title="PROTEUS home"><img src="/proteus_logo.png" alt="PROTEUS" /></a>
      <a class="pt-tool" href="/champ" title="CHAMP">CHAMP</a>
    </div>
    <button class="pt-menu-btn" aria-label="Menu" onclick="document.getElementById('ptNav').classList.toggle('pt-open')">&#9776;</button>
    <nav class="pt-links" id="ptNav">
      <a href="/#about">About</a>
      <a href="/#tools">Tools &amp; Databases</a>
      <a href="/#contact">Contact</a>
      <a class="pt-lab" href="https://lewis.uga.edu/" target="_blank" rel="noopener">Lewis Lab &#8599;</a>
      <a class="pt-lab" id="pt-nav-user" href="/user_login.php">Sign in</a>
      <a class="pt-lab" id="pt-nav-login" href="/login.php" style="display:none">Admin Dashboard</a>
    </nav>
  </div>
</header>
<main>

<div class="hero">
  <img class="hero-logo" src="/champ/champ_logo.png" alt="CHAMP logo" width="420" height="420">
  <div class="hero-text">
    <h1>CHAMP</h1>
    <p>Three predictions, reported separately, plus a fourth evolutionary track for sequences
    with a cached UniRef50 profile. CHAMP scores a protein sequence along independent tracks
    instead of merging them. A single combined score hides which regime a segment belongs to:
    an amyloid core and a Q/N prion-like domain are both "aggregation-prone", but they are not
    the same thing.</p>
    <div class="acro">
      <span><b>CH</b>ameleon</span><span><b>A</b>myloid</span><span><b>M</b>isfolding</span><span><b>P</b>rion</span>
    </div>
  </div>
</div>

<?php if ($error): ?><div class="err"><?= $h($error) ?></div><?php endif; ?>

<?php /* The submit form is hidden once a result is on screen: the page is then a
         report, and a "New run" button at the bottom is a clearer exit than a
         form competing with the results. On an error $data is null, so the form
         stays up with the user's input intact for a retry. */ ?>
<?php if (!$data && !$panel): ?>
<form class="card" method="post" enctype="multipart/form-data" id="f">
  <div class="tabs" role="tablist">
    <button type="button" role="tab" data-src="paste"   aria-selected="true">Paste sequence</button>
    <button type="button" role="tab" data-src="file"    aria-selected="false">Upload FASTA</button>
    <button type="button" role="tab" data-src="uniprot" aria-selected="false">UniProt accession</button>
  </div>
  <input type="hidden" name="source" id="source" value="<?= $h($form['source']) ?>">

  <div data-pane="paste">
    <label for="seq">Protein sequence (plain or single-record FASTA)</label>
    <textarea id="seq" name="seq" placeholder="MDTDKLISEAESHFSQGNHAEAVAKLTSAAQSNPNDEQMSTIESLIQKIAGYVMDNRSGGSDASQDRAAGGGSSFMNTLMADSKGSSQTQLGKLALLATV..."><?= $h($form['seq']) ?></textarea>
    <p class="muted" style="margin:8px 0 0">Try:
      <?php foreach (EXAMPLES as $k => $ex): ?>
        <button type="button" class="btn sec ex" data-seq="<?= $h($ex['seq']) ?>"><?= $h($ex['name']) ?></button>
      <?php endforeach; ?>
    </p>
  </div>

  <div data-pane="file" hidden>
    <label for="fasta">FASTA file (one sequence, or a panel of constructs, max 2 MB)</label>
    <input type="file" id="fasta" name="fasta" accept=".fasta,.fa,.faa,.fas,.seq,.txt">
    <p class="muted" style="margin:8px 0 0">A single record is analysed on its own, exactly as a pasted sequence is.
      <strong>Two records or more are read as a panel of constructs of one protein:</strong> the first record is
      taken as the wild type, every other record is aligned to it, and the report shows what the differences did to
      the aggregation pattern, in wild-type residue numbering. Up to <?= number_format(PANEL_MAX_RECORDS) ?> records,
      a reference of up to <?= number_format(PANEL_MAX_WT_LEN) ?> residues, and
      <?= number_format(PANEL_MAX_TOTAL) ?> residues in total.</p>
  </div>

  <div data-pane="uniprot" hidden>
    <label for="acc">UniProt accession</label>
    <input type="text" id="acc" name="acc" value="<?= $h($form['acc']) ?>" placeholder="P25367" autocapitalize="characters" spellcheck="false">
    <p class="muted" style="margin:8px 0 0">The sequence is fetched server-side from UniProtKB. Use the accession (P25367), not the entry name.</p>
  </div>

  <div class="row" style="margin-top:16px;align-items:flex-end">
    <div style="max-width:190px">
      <label for="window">Smoothing window</label>
      <select id="window" name="window">
        <?php foreach (WINDOWS as $w): ?>
          <option value="<?= $w ?>"<?= $w === (int)$form['window'] ? ' selected' : '' ?>><?= $w ?> residues</option>
        <?php endforeach; ?>
      </select>
    </div>
    <div style="flex:0 0 auto"><button class="btn" type="submit">Analyse</button></div>
  </div>
</form>
<?php endif; ?>

<?php /* On a result page this is reference material sitting above the numbers
         the user came for, so it collapses to a single header row. On the form
         page there is nothing to get in the way of, so it stays open and keeps
         its <h2>. The body is written once and only the wrapper differs. */ ?>
<div class="card">
<?php if ($data || $panel): ?>
  <details class="fold">
    <summary>What each track predicts<span class="hint">reference</span></summary>
<?php else: ?>
  <h2>What each track predicts</h2>
<?php endif; ?>
  <div class="legend">
    <?php foreach (TRACKS as $k => $t): ?>
      <div style="border-color:<?= $h($t['colour']) ?>">
        <b><?= $h($t['label']) ?></b><span><?= $h($t['blurb']) ?></span>
      </div>
    <?php endforeach; ?>
  </div>
  <p class="muted" style="margin:12px 0 0">A threshold crossing is only called a <strong>segment</strong> if it spans at
  least the smoothing window (minimum <?= MIN_REGION_LEN ?> residues). Amyloid and chameleon cores are multi-residue, so isolated
  single-residue crossings are smoothing artefacts. Shorter runs are still shown, greyed, and the raw per-residue
  profile is never filtered.</p>
  <details>
    <summary>Advanced / future: structural chameleon prediction (CSSP)</summary>
    <p class="muted">Predicting <em>which</em> conformation a chameleon segment adopts requires a 3D structure as
    input, not just a sequence. Sequence-only scores are mathematically capped at AUC 0.5 on that task. A
    structure-aware tab is planned; the tracks above are all sequence-based.</p>
  </details>
<?php if ($data || $panel): ?>
  </details>
<?php endif; ?>
</div>

<?php if ($panel && $panelSeq === null): ?>
<?php
  /* ---------------------------------------------------------------- panel view
     A multi-record FASTA is read as a panel of CONSTRUCTS of one protein: the
     first record is the reference, every other record is compared against it,
     and everything is reported in reference numbering. What the reader wants to
     know is not what each construct scores but whether the places where it
     differs from the reference changed the aggregation pattern, so the whole
     view is differential. */
  $pw       = $panel['wt'];
  $pn       = (int)$pw['n'];
  $pWindow  = (int)$panel['window'];
  $pEps     = (float)$panel['epsilon'];
  $pMinLen  = (int)$panel['min_region_len'];
  $pPeptide = !empty($panel['peptide_mode']);
  $vars     = $panel['variants'];

  // Tally by the strongest verdict any track gives a construct. Rows the core
  // could not compare are counted apart rather than folded into "no change",
  // which would be a claim about them that was never made.
  $tally = ['calls' => 0, 'score' => 0, 'none' => 0, 'nc' => 0];
  foreach ($vars as $v) {
      if (empty($v['comparable'])) { $tally['nc']++; continue; }
      $r = (int)($v['rank'] ?? 0);
      if ($r >= 2)      $tally['calls']++;
      elseif ($r === 1) $tally['score']++;
      else              $tally['none']++;
  }

  // Browser payload. Short keys and the sparse difference only: a panel of 1000
  // constructs would otherwise ship several megabytes of zeros to say that
  // nothing happened outside the mutated windows.
  $ptracks = [];
  foreach (PANEL_TRACKS as $k) {
      $t = $pw['tracks'][$k];
      $ptracks[] = [
          'key' => $k, 'label' => TRACKS[$k]['label'], 'colour' => TRACKS[$k]['colour'],
          'policy' => $t['policy'], 'score' => $t['score'], 'threshold' => $t['threshold'],
          'segments' => $t['segments'], 'short_runs' => $t['short_runs'],
          'peptide' => $t['peptide'],
      ];
  }
  $pvars = [];
  foreach ($vars as $v) {
      $marks = [];
      foreach (($v['diffs'] ?? []) as $d) {
          if ($d['type'] === 'sub')      $marks[] = [$d['wt_pos'], $d['wt_pos'], 0];
          elseif ($d['type'] === 'del')  $marks[] = [$d['wt_start'], $d['wt_end'], 1];
          else                           $marks[] = [max(1, (int)$d['after_wt']), max(1, (int)$d['after_wt']), 2];
      }
      $row = [
          'i' => $v['i'], 'name' => $v['name'], 'n' => $v['n'],
          'ok' => !empty($v['comparable']),
          'reason' => $v['reason'] ?? '',
          'id' => $v['identity'], 'cov' => $v['coverage'],
          'lab' => $v['diff_label'] ?? '', 'marks' => $marks,
          'del' => $v['deleted'] ?? [], 'rank' => $v['rank'] ?? 0,
          'md' => $v['max_abs_delta'] ?? 0,
      ];
      $row['t'] = [];
      foreach (PANEL_TRACKS as $k) {
          $t = $v['tracks'][$k] ?? null;
          if (!$t) continue;
          $row['t'][$k] = [
              'v' => $t['verdict'], 'm' => $t['max_abs_delta'], 'p' => $t['max_delta_pos'],
              'g' => isset($t['gained']) ? count($t['gained']) : 0,
              'l' => isset($t['lost']) ? count($t['lost']) : 0,
              's' => isset($t['shifted']) ? count($t['shifted']) : 0,
              'o' => isset($t['outside']) ? count($t['outside']) : 0,
              'ins' => isset($t['insertion_segments']) ? count($t['insertion_segments']) : 0,
              'd' => $t['delta'],
          ];
          if ($pPeptide && isset($t['peptide_delta'])) {
              $row['t'][$k]['pd'] = $t['peptide_delta'];
              $row['t'][$k]['pv'] = $t['var_peptide'];
          }
      }
      // Cast so a construct with no comparable tracks encodes as {} rather than
      // [], which the browser would then index numerically instead of by key.
      $row['t'] = (object)$row['t'];
      $pvars[] = $row;
  }
?>
<div class="card">
  <div class="row" style="justify-content:space-between;align-items:baseline">
    <div>
      <label style="margin:0">Construct panel</label>
      <p class="muted" style="margin:2px 0 0">
        <?= $h($pw['name']) ?> · <?= $pn ?> residues · <?= count($vars) ?> construct<?= count($vars) === 1 ? '' : 's' ?>
        · window <?= $pWindow ?><?= $pPeptide ? ' · scored as whole peptides' : '' ?>
        <?= $panel['file'] ? ' · ' . $h($panel['file']) : '' ?>
      </p>
    </div>
    <div style="flex:0 0 auto">
      <a class="btn sec" href="?job=<?= $h($jobId) ?>&amp;dl=summary">Summary CSV</a>
      <a class="btn sec" href="?job=<?= $h($jobId) ?>&amp;dl=aln">Alignment</a>
      <a class="btn sec" href="?job=<?= $h($jobId) ?>&amp;dl=panel">Panel JSON</a>
    </div>
  </div>

  <div class="verdict" style="margin-top:18px">
    <div<?= $tally['calls'] ? '' : ' class="none"' ?>>
      <div class="k"><i style="background:#d55e00"></i>Segment calls changed</div>
      <b><?= $tally['calls'] ?></b>
      <div class="sub">a segment gained, lost or moved on at least one track</div>
    </div>
    <div<?= $tally['score'] ? '' : ' class="none"' ?>>
      <div class="k"><i style="background:#e69f00"></i>Score moved only</div>
      <b><?= $tally['score'] ?></b>
      <div class="sub">profile moved by <?= number_format($pEps, 2) ?> or more, same calls</div>
    </div>
    <div<?= $tally['none'] ? '' : ' class="none"' ?>>
      <div class="k"><i style="background:#8aa2b5"></i>No change</div>
      <b><?= $tally['none'] ?></b>
      <div class="sub">nothing moved by the reporting threshold</div>
    </div>
    <?php if ($tally['nc']): ?>
    <div>
      <div class="k"><i style="background:#b6c3ce"></i>Not compared</div>
      <b><?= $tally['nc'] ?></b>
      <div class="sub">too different from the reference to align against it</div>
    </div>
    <?php endif; ?>
  </div>

  <p class="muted" style="margin:14px 0 0">
    Difference matrix per track:
    <?php foreach (PANEL_TRACKS as $k): ?>
      <a href="?job=<?= $h($jobId) ?>&amp;dl=delta&amp;track=<?= $h($k) ?>"><?= $h(TRACKS[$k]['label']) ?></a><?= $k === PANEL_TRACKS[count(PANEL_TRACKS) - 1] ? '' : ' · ' ?>
    <?php endforeach; ?>
    (reference positions down, constructs across; an empty cell is a residue the construct does not have, which is not the same as a zero).
  </p>

  <?php
    $ast = $panel['aligner']['stats'] ?? [];
    $aerr = $panel['aligner']['error'] ?? null;
  ?>
  <p class="muted" style="margin:8px 0 0">
    Alignment: <?= (int)($ast['positional'] ?? 0) ?> compared position by position,
    <?= (int)($ast['trivial'] ?? 0) ?> resolved as a pure insertion or deletion,
    <?= (int)($ast['needle'] ?? 0) ?> aligned with EMBOSS needle<?= (int)($ast['unaligned'] ?? 0) ? ', ' . (int)$ast['unaligned'] . ' not aligned' : '' ?>.
    Identity is measured over the residues a construct and the reference share, so neither a truncation nor an
    internal deletion counts against it; coverage reports those separately.
  </p>
  <?php if ($aerr): ?>
    <div class="err" style="margin-top:12px">The aligner could not be run (<?= $h($aerr) ?>), so constructs
      that need a real alignment are listed but not compared. Straight truncations and insertions are unaffected.</div>
  <?php endif; ?>

  <?php if (!empty($panel['skipped'])): ?>
    <details style="margin-top:12px">
      <summary><?= count($panel['skipped']) ?> record<?= count($panel['skipped']) === 1 ? '' : 's' ?> skipped</summary>
      <p class="muted" style="margin:8px 0">One unusable record does not fail a panel. These were set aside and
        everything else was analysed.</p>
      <table><thead><tr><th>Record</th><th>Name</th><th>Why</th></tr></thead><tbody>
      <?php foreach ($panel['skipped'] as $s): ?>
        <tr><td><?= (int)$s['i'] + 1 ?></td><td><?= $h($s['label']) ?></td><td><?= $h($s['reason']) ?></td></tr>
      <?php endforeach; ?>
      </tbody></table>
    </details>
  <?php endif; ?>
</div>

<div class="card">
  <div class="row" style="justify-content:space-between;align-items:baseline">
    <div>
      <label style="margin:0">Reference</label>
      <p class="muted" style="margin:2px 0 0"><?= $h($pw['name']) ?>, record 1. Every position below is numbered
        against this sequence.</p>
    </div>
    <div style="flex:0 0 auto"><a class="btn sec" href="?job=<?= $h($jobId) ?>&amp;seq=0">Full report for the reference</a></div>
  </div>
  <div class="verdict" style="margin-top:18px">
    <?php foreach (PANEL_TRACKS as $k):
      $t = $pw['tracks'][$k];
      $nk = $t['policy'] === 'calls' ? count($t['segments']) : 0; ?>
      <div<?= $nk ? '' : ' class="none"' ?>>
        <div class="k"><i style="background:<?= $h(TRACKS[$k]['colour']) ?>"></i><?= $h(TRACKS[$k]['label']) ?></div>
        <?php if ($t['policy'] === 'unavailable'): ?>
          <b>Not applicable</b><div class="sub">below <?= V2_MIN_LEN ?> residues</div>
        <?php elseif ($t['policy'] === 'profile_only'): ?>
          <b>Profile only</b><div class="sub">no calibrated threshold at this length, compared on the profile alone</div>
        <?php elseif ($pPeptide): ?>
          <b><?= number_format((float)$t['peptide'], 3) ?></b>
          <div class="sub">whole-peptide score, threshold <?= number_format((float)$t['threshold'], 3) ?></div>
        <?php else: ?>
          <b><?= $nk ?> segment<?= $nk === 1 ? '' : 's' ?></b>
          <div class="sub"><?= $nk ? 'in the reference' : 'none above threshold for ' . $pMinLen . '+ residues' ?></div>
        <?php endif; ?>
      </div>
    <?php endforeach; ?>
  </div>
</div>

<div class="card">
  <div class="row" style="justify-content:space-between;align-items:flex-end">
    <div>
      <label style="margin:0">Difference map</label>
      <p class="muted" style="margin:2px 0 0">One row per construct, reference position across. Colour is the change
        in score against the reference: <b style="color:#d55e00">warmer</b> where the construct scores higher,
        <b style="color:#0072b2">cooler</b> where it scores lower, blank where the residue is unchanged and hatched
        grey where the construct does not have that residue at all.</p>
    </div>
    <div style="flex:0 0 auto;min-width:230px">
      <label for="hmtrack">Track</label>
      <select id="hmtrack">
        <?php foreach (PANEL_TRACKS as $k): ?>
          <option value="<?= $h($k) ?>"><?= $h(TRACKS[$k]['label']) ?></option>
        <?php endforeach; ?>
      </select>
    </div>
  </div>
  <!-- The map is windowed: #hmspacer carries the full height of the panel and
       owns the scrollbar, while #heat holds only the slice near the viewport and
       is moved into place with a transform. At 10000 constructs the whole map
       would be an 80 MB ImageData and a 20000px canvas, which exceeds WebKit's
       total canvas area cap outright and comes back blank on Safari.
       The canvas is absolutely positioned rather than sticky on purpose: a
       dropped scroll frame then leaves a correctly placed stale slice, whose
       unpainted edge is white and reads as "no change", instead of the previous
       rows drawn at the new position, which would be actively wrong on a map
       whose entire point is which row is which. -->
  <div id="hmwrap" style="margin-top:14px;border:1px solid var(--pt-line);border-radius:10px 10px 0 0;border-bottom:0;overflow:auto;max-height:520px;background:#fff;position:relative">
    <div id="hmspacer" style="position:relative;width:100%">
      <canvas id="heat" style="display:block;cursor:crosshair;position:absolute;top:0;left:0"></canvas>
    </div>
  </div>
  <!-- The ruler is a SEPARATE canvas outside the scroll box, so it stays put
       while a tall map scrolls. Both are laid out at the same width and share
       the same left gutter, which is what keeps them aligned. -->
  <div style="border:1px solid var(--pt-line);border-top:0;border-radius:0 0 10px 10px;background:#fff">
    <canvas id="heataxis" style="display:block"></canvas>
  </div>
  <div class="row" style="margin-top:10px;justify-content:space-between;align-items:center">
    <div class="muted" id="hmscale"></div>
    <div class="muted" id="hmhover" style="font-family:ui-monospace,Menlo,monospace">&nbsp;</div>
  </div>
</div>

<div class="card">
  <div class="row" style="justify-content:space-between;align-items:flex-end">
    <div>
      <label style="margin:0">Construct against the reference</label>
      <p class="muted" style="margin:2px 0 0">Grey is the reference, colour is the construct, in reference
        numbering. Vertical bands mark where the two sequences differ.</p>
    </div>
    <div style="flex:0 0 auto;min-width:320px">
      <label for="cmpsel">Construct</label>
      <select id="cmpsel"></select>
    </div>
  </div>
  <div style="position:relative;height:320px;margin-top:14px"><canvas id="cmpchart"></canvas></div>
  <div id="cmpnote" style="margin-top:12px"></div>
  <p style="margin-top:12px">
    <a class="btn sec" id="cmpopen" href="#">Full report for this construct</a>
    <a class="btn sec" id="cmpcsv" href="#">Its per-residue CSV</a>
  </p>
</div>

<div class="card">
  <div class="row" style="justify-content:space-between;align-items:flex-end">
    <div>
      <label style="margin:0">All constructs</label>
      <p class="muted" style="margin:2px 0 0">Click a row to load it into the chart above.</p>
    </div>
    <div style="flex:1 1 220px;max-width:320px">
      <label for="pfilter">Filter by name or difference</label>
      <input type="text" id="pfilter" placeholder="A30P, del, ..." autocomplete="off">
    </div>
    <div style="flex:0 0 auto;min-width:220px">
      <label for="psort">Sort</label>
      <div class="row" style="gap:6px;flex-wrap:nowrap;align-items:stretch">
        <select id="psort" style="flex:1 1 auto;min-width:0">
          <option value="file">File order</option>
          <option value="effect">Largest effect first</option>
          <option value="delta">Largest score change first</option>
          <option value="name">Name</option>
          <option value="len">Length</option>
        </select>
        <!-- One toggle rather than a second entry per mode in the menu. Each
             option above already names its own direction ("Largest ... first"),
             so a global Ascending/Descending control would contradict half of
             them; reversing whatever the chosen mode does leaves every default
             exactly as it was and still reaches the other end of all five. -->
        <button type="button" class="btn sec" id="prev" aria-pressed="false"
                title="Reverse the sort order" style="flex:0 0 auto;padding:0 12px">
          <span aria-hidden="true" id="prevglyph">&darr;</span>
          <span class="sr-only">Reverse sort order</span>
        </button>
      </div>
    </div>
  </div>
  <!-- max-height is applied from JS, and only for panels big enough to need it,
       so a twelve-construct panel still flows in the page as it always did. -->
  <div id="ptscroll" style="overflow:auto;margin-top:14px">
    <table id="ptable">
      <thead><tr>
        <th>#</th><th>Construct</th><th>Length</th><th>Identity</th><th>Coverage</th><th>Differences</th>
        <?php foreach (PANEL_TRACKS as $k): ?>
          <th><span style="display:inline-block;width:9px;height:9px;border-radius:2px;background:<?= $h(TRACKS[$k]['colour']) ?>"></span>
            <?= $h(TRACKS[$k]['label']) ?></th>
        <?php endforeach; ?>
      </tr></thead>
      <tbody></tbody>
    </table>
  </div>
  <p class="muted" id="pcount" style="margin:10px 0 0"></p>
</div>

<div class="card">
  <details class="fold">
    <summary>How to read a construct panel<span class="hint">reference</span></summary>
    <p class="muted" style="margin:0 0 10px"><strong>A score change is always local. A call change need not be.</strong>
      Every track is a mean over a sliding window, so a substitution at position p can only move the profile
      inside p ± <?= (int)floor($pWindow / 2) ?> residues, and an indel only around its own junction. If the map above shows colour far from
      any difference, that is a bug rather than biology. Segment calls are different: a difference that lands inside
      a run above threshold can split it in two, and each half may then fall below the <?= $pMinLen ?>-residue minimum, so a
      segment can be lost at positions whose score never moved. Both are reported, separately, for that reason.</p>
    <p class="muted" style="margin:0 0 10px"><strong>Lost is not the same as absent.</strong> A reference segment that
      falls outside the stretch a construct covers is counted as outside the construct, not as lost. Only a segment
      inside the covered stretch that is no longer called counts as lost.</p>
    <p class="muted" style="margin:0 0 10px"><strong>Insertions have no reference coordinates.</strong> Residues a
      construct has and the reference does not cannot appear on a reference axis, so they are not in the map or the
      difference matrix. Where a segment is called inside one it is counted in the table and named in the chart
      note, and the construct's own full report shows it in its own numbering.</p>
    <p class="muted" style="margin:0"><strong>The evolutionary track is not run on a panel.</strong> It only covers
      the 323 sequences with a cached UniRef50 profile, so on a set of constructs it would report Not available for
      every row. The three tracks above are computed for every record.</p>
  </details>
</div>

<script id="champ-panel-data" type="application/json"><?= json_encode([
    'n' => $pn, 'sequence' => $pw['sequence'], 'name' => $pw['name'],
    'window' => $pWindow, 'eps' => $pEps, 'minLen' => $pMinLen,
    'peptide' => $pPeptide, 'job' => $jobId,
    'tracks' => $ptracks, 'variants' => $pvars,
    'verdicts' => VERDICTS,
], JSON_UNESCAPED_SLASHES) ?></script>
<script>
(function(){
  var P = JSON.parse(document.getElementById('champ-panel-data').textContent);
  var TR = {}; P.tracks.forEach(function(t){ TR[t.key] = t; });
  var TONE = { ok:'#8aa2b5', warn:'#e69f00', up:'#d55e00', down:'#0072b2', na:'#b6c3ce' };

  function chip(key){
    var v = P.verdicts[key] || { label: key, tone: 'na', why: '' };
    return '<span class="chip" style="border-color:' + TONE[v.tone] + ';color:' + TONE[v.tone]
         + '" title="' + v.why.replace(/"/g,'&quot;') + '">' + v.label + '</span>';
  }
  function fmt(x){ return (x >= 0 ? '+' : '') + x.toFixed(3); }

  // Dense difference for one construct on one track, rebuilt from the sparse
  // form. null where the construct has no such residue, so the line breaks
  // there instead of being drawn through a deletion at zero.
  function dense(v, key){
    var t = v.t[key], out = new Array(P.n).fill(0), i, r;
    if (!t) return null;
    for (i = 0; i < t.d.pos.length; i++) out[t.d.pos[i] - 1] = t.d.val[i];
    for (i = 0; i < v.del.length; i++){
      r = v.del[i];
      for (var x = r[0]; x <= r[1]; x++) out[x - 1] = null;
    }
    return out;
  }

  /* ------------------------------------------------------------- heat map */
  var heat = document.getElementById('heat');
  var hctx = heat.getContext('2d');
  var rows = P.variants.filter(function(v){ return v.ok; });
  var order = rows.slice();
  var hmTrack = P.tracks[0].key;
  var hmwrap = document.getElementById('hmwrap');
  var hmspacer = document.getElementById('hmspacer');

  /* One-time indexes. Each of these replaces a scan that used to run per
     keystroke, per chart frame or per scroll frame; at 10000 constructs that is
     the difference between a responsive page and a locked tab. */
  var BY = {};                       // v.i -> variant, was a linear scan
  var COLL = new Intl.Collator(undefined, { sensitivity: 'base' });
  var SCALE = {};                    // track key -> colour scale
  (function index(){
    P.variants.forEach(function(v){
      BY[v.i] = v;
      // Lowercased once here instead of twice per variant per keystroke.
      v._lc = v.name.toLowerCase();
      v._lclab = (v.lab || '').toLowerCase();
    });
    // NOTE: the scale is computed over `rows`, every comparable construct, and
    // deliberately NOT over the filtered `order`. It is a property of the panel,
    // not of the current view, so the colours mean the same thing before and
    // after you type in the filter box. Recomputing it from `order` would make
    // every colour on the map jump around as the filter narrows.
    P.tracks.forEach(function(t){
      var m = 0;
      rows.forEach(function(v){ if (v.t[t.key] && v.t[t.key].m > m) m = v.t[t.key].m; });
      SCALE[t.key] = Math.max(0.1, Math.ceil(m * 20) / 20);
    });
  })();

  /* Windowing state for the map. Was a set of expandos on the canvas element;
     it now has to outlive a repaint, because a scroll repaints the slice
     without recomputing the geometry. */
  var VS = { R:0, rowH:0, gut:0, W:0, plotW:0, viewH:0, max:0,
             first:0, last:0, bandTop:0, bandRows:0, raf:0, off:null, dirty:true };
  var OVERSCAN = 40;                 // rows painted beyond the viewport, each side
  var gapBuf = null, dBuf = null;    // reused across rows; were per-row allocations
  var nameFit = {};                  // memoised gutter-label truncation

  /* Geometry only. Runs when the LIST changes (filter, sort, track) or the box
     is resized, never on scroll. Everything here depends on R, the box width and
     the row height, none of which a scroll can change. */
  function layoutHeat(){
    var n = P.n, R = order.length;
    VS.R = R;
    VS.max = SCALE[hmTrack];

    if (!R){
      // An over-narrow filter used to leave the previous ruler and the previous
      // "... 1000 constructs" caption sitting under an empty map. With a live
      // filter over ten thousand rows this is reached on most partial queries,
      // so it has to say something true.
      hmspacer.style.height = '0px';
      heat.width = 10; heat.height = 10;
      heat.style.width = '10px'; heat.style.height = '10px';
      heat.style.transform = 'translateY(0px)';
      VS.first = VS.last = VS.bandRows = 0;
      drawAxis(Math.max(320, hmwrap.clientWidth - 2), 0, n);
      document.getElementById('hmscale').textContent = 'No constructs match the filter.';
      return;
    }

    var rowH = R <= 40 ? 14 : (R <= 120 ? 6 : (R <= 400 ? 3 : 2));
    // Set the spacer BEFORE measuring the width. The scrollbar only exists once
    // the content is tall enough to need it, and measuring first reports a box
    // ~15px wider than the map will actually be, which then leaves the map
    // horizontally out of step with the fixed ruler below it.
    hmspacer.style.height = (R * rowH) + 'px';

    var W = Math.max(320, hmwrap.clientWidth - 2);
    // A name gutter only where a row is tall enough to write in. Past that the
    // map is a survey rather than a list, and the hover readout and the table
    // below name the rows instead.
    var gut = rowH >= 12 ? Math.min(220, Math.round(W * 0.22)) : 0;

    VS.rowH = rowH; VS.W = W; VS.gut = gut; VS.plotW = W - gut;
    VS.viewH = hmwrap.clientHeight;
    heat.width = W; heat.style.width = W + 'px';
    VS.dirty = true;

    drawAxis(W, gut, n);
    document.getElementById('hmscale').innerHTML =
      'Scale: &minus;' + VS.max.toFixed(2) + ' to +' + VS.max.toFixed(2) + ' on ' + TR[hmTrack].label
      + ' · ' + R + ' construct' + (R === 1 ? '' : 's') + ' · ' + n + ' reference positions'
      + (rowH <= 3 ? ' · rows are ' + rowH + ' px, scroll for the rest' : '');
  }

  /* Paints only the rows near the viewport. This is the whole reason a
     10000-construct panel renders at all: the full map would be an
     n x R ImageData (80 MB at the cap) inside an R*rowH canvas (20000px), and
     the product of those two exceeds WebKit's total canvas area limit, so
     Safari returns a blank canvas rather than an error. */
  function paintHeatSlice(){
    var n = P.n, R = VS.R, rowH = VS.rowH;
    if (!R || !rowH) return;
    var st = hmwrap.scrollTop;

    // Hysteresis. At rowH 2 the first visible row changes every 2px scrolled, so
    // repainting whenever it changes means repainting every frame. With an
    // overscan of 40 rows we can wait until the viewport comes within 8 rows of
    // the painted band's edge, which is roughly one repaint per 32 rows.
    var safe = 8 * rowH;
    if (!VS.dirty && VS.bandRows
        && st >= VS.bandTop + safe
        && st + VS.viewH <= VS.bandTop + VS.bandRows * rowH - safe) return;

    var first = Math.max(0, Math.floor(st / rowH) - OVERSCAN);
    var last  = Math.min(R, Math.ceil((st + VS.viewH) / rowH) + OVERSCAN);
    var cnt   = last - first;
    if (cnt <= 0) return;

    var key = hmTrack, max = VS.max, gut = VS.gut, W = VS.W, plotW = VS.plotW;

    // Built at one pixel per residue per construct and then scaled up, which is
    // both faster than a fillRect per cell and exact: no cell can be dropped
    // between pixels the way per-cell rounding drops them.
    var img = hctx.createImageData(n, cnt);
    var D = img.data;
    if (!gapBuf || gapBuf.length !== n + 1){ gapBuf = new Uint8Array(n + 1); dBuf = new Float32Array(n); }
    var gap = gapBuf, d = dBuf;

    for (var r = first; r < last; r++){
      var rr = r - first;                 // row within the BUFFER
      gap.fill(0); d.fill(0);
      var v = order[r], t = v.t[key];
      v.del.forEach(function(g){ for (var x = g[0]; x <= g[1]; x++) gap[x] = 1; });
      if (t) for (var i = 0; i < t.d.pos.length; i++) d[t.d.pos[i] - 1] = t.d.val[i];
      for (var c = 0; c < n; c++){
        var o = (rr * n + c) * 4, R8 = 255, G8 = 255, B8 = 255;
        if (gap[c + 1]){
          // The hatch phase is keyed on `r`, the row's index in `order`, NOT on
          // `rr`. Using the buffer row would re-phase the diagonal at every
          // repaint and the hatching would visibly crawl as you scroll.
          var hatch = ((c + r) % 4 === 0) ? 198 : 232;      // hatched, not solid:
          R8 = G8 = B8 = hatch;                              // "no residue", not "no change"
        } else if (d[c] !== 0){
          var f = Math.min(1, Math.abs(d[c]) / max);
          if (d[c] > 0){ R8 = 255; G8 = Math.round(255 - 160 * f); B8 = Math.round(255 - 245 * f); }
          else         { R8 = Math.round(255 - 255 * f); G8 = Math.round(255 - 141 * f); B8 = 255; }
        }
        D[o] = R8; D[o+1] = G8; D[o+2] = B8; D[o+3] = 255;
      }
    }

    if (!VS.off) VS.off = document.createElement('canvas');
    var off = VS.off;
    if (off.width !== n || off.height !== cnt){ off.width = n; off.height = cnt; }
    off.getContext('2d').putImageData(img, 0, 0);

    var bandTop = first * rowH, bandH = cnt * rowH;
    heat.height = bandH;
    heat.style.height = bandH + 'px';
    heat.style.transform = 'translateY(' + bandTop + 'px)';
    hctx.imageSmoothingEnabled = false;
    hctx.clearRect(0, 0, W, bandH);
    hctx.drawImage(off, 0, 0, n, cnt, gut, 0, plotW, bandH);

    if (gut){
      hctx.fillStyle = '#5a7184';
      hctx.font = '11.5px Inter, system-ui, sans-serif';
      hctx.textAlign = 'right'; hctx.textBaseline = 'middle';
      for (var q = first; q < last; q++){
        var raw = order[q].name, ck = raw + '@' + gut, nm = nameFit[ck];
        if (nm === undefined){
          nm = raw;
          while (nm.length > 4 && hctx.measureText(nm).width > gut - 14) nm = nm.slice(0, -2) + '\u2026';
          nameFit[ck] = nm;
        }
        hctx.fillText(nm, gut - 8, (q - first) * rowH + rowH / 2);
      }
      hctx.strokeStyle = '#e3ebf2'; hctx.lineWidth = 1;
      hctx.beginPath(); hctx.moveTo(gut - 0.5, 0); hctx.lineTo(gut - 0.5, bandH); hctx.stroke();
    }

    VS.first = first; VS.last = last; VS.bandTop = bandTop; VS.bandRows = cnt;
    VS.dirty = false;
  }

  function hmOnScroll(){
    if (VS.raf) return;
    VS.raf = requestAnimationFrame(function(){ VS.raf = 0; paintHeatSlice(); });
  }
  hmwrap.addEventListener('scroll', hmOnScroll, { passive: true });

  // Residue ruler under the map. Ticks land on round numbers rather than on
  // even divisions of the width, because a reader matching a band to a mutation
  // is looking for "around 60", not for "the 37th of 500".
  function drawAxis(W, gut, n){
    var ax = document.getElementById('heataxis'), c = ax.getContext('2d');
    var H = 24;
    ax.width = W; ax.height = H; ax.style.width = W + 'px'; ax.style.height = H + 'px';
    c.clearRect(0, 0, W, H);
    var plot = W - gut;
    // How many labels fit, at roughly 90 px each, then round the interval to a
    // 1/2/5 x power of ten so the numbers read as residue landmarks.
    var target = Math.max(3, Math.round(plot / 90));
    var raw = n / target, pow = Math.pow(10, Math.floor(Math.log10(raw)));
    var step = pow * (raw / pow >= 5 ? 5 : raw / pow >= 2 ? 2 : 1);
    c.fillStyle = '#5a7184'; c.strokeStyle = '#c3d2df'; c.lineWidth = 1;
    c.font = '11px Inter, system-ui, sans-serif';
    c.textAlign = 'center'; c.textBaseline = 'top';
    for (var x = step; x <= n; x += step){
      var px = gut + (x - 0.5) / n * plot;
      c.beginPath(); c.moveTo(px + 0.5, 0); c.lineTo(px + 0.5, 5); c.stroke();
      // The last tick sits at the very edge, where a centred label loses its
      // final digit to the canvas boundary.
      var half = c.measureText(String(x)).width / 2;
      c.textAlign = px + half > W - 1 ? 'right' : 'center';
      c.fillText(String(x), px + half > W - 1 ? W - 1 : px, 7);
      c.textAlign = 'center';
    }
    c.beginPath(); c.moveTo(gut + 0.5, 0); c.lineTo(gut + 0.5, 5); c.stroke();
    c.textAlign = 'left'; c.fillText('1', gut + 2, 7);
  }

  function heatHit(ev){
    if (!VS.rowH || !order.length) return null;
    // The canvas is absolutely positioned inside the scrolling box, so its
    // bounding rect already moves with the scroll and its top edge IS row
    // VS.first. Adding scrollTop here would count the scroll twice.
    var b = heat.getBoundingClientRect();
    if (ev.clientX - b.left < VS.gut) return null;
    var r = VS.first + Math.floor((ev.clientY - b.top) / VS.rowH);
    var c = Math.floor((ev.clientX - b.left - VS.gut) / VS.plotW * P.n) + 1;
    if (r < VS.first || r >= VS.last || r >= order.length || c < 1 || c > P.n) return null;
    return { v: order[r], pos: c };
  }
  heat.addEventListener('mousemove', function(ev){
    var hit = heatHit(ev), el = document.getElementById('hmhover');
    if (!hit){ el.innerHTML = '&nbsp;'; return; }
    var t = hit.v.t[hmTrack], d = 0, gapped = false;
    hit.v.del.forEach(function(g){ if (hit.pos >= g[0] && hit.pos <= g[1]) gapped = true; });
    if (t) for (var i = 0; i < t.d.pos.length; i++) if (t.d.pos[i] === hit.pos) d = t.d.val[i];
    el.textContent = hit.v.name + ' · ' + P.sequence[hit.pos - 1] + hit.pos + ' · '
      + (gapped ? 'not present in this construct' : (d ? fmt(d) : 'no change'));
  });
  heat.addEventListener('mouseleave', function(){ document.getElementById('hmhover').innerHTML = '&nbsp;'; });
  heat.addEventListener('click', function(ev){
    var hit = heatHit(ev);
    if (hit) select(hit.v.i);
  });
  document.getElementById('hmtrack').addEventListener('change', function(){
    // Switching track changes the colours and the scale caption but not a single
    // dimension, so this is a repaint, not a relayout.
    hmTrack = this.value;
    VS.max = SCALE[hmTrack];
    VS.dirty = true;
    document.getElementById('hmscale').innerHTML =
      'Scale: &minus;' + VS.max.toFixed(2) + ' to +' + VS.max.toFixed(2) + ' on ' + TR[hmTrack].label
      + ' · ' + VS.R + ' construct' + (VS.R === 1 ? '' : 's') + ' · ' + P.n + ' reference positions'
      + (VS.rowH <= 3 ? ' · rows are ' + VS.rowH + ' px, scroll for the rest' : '');
    paintHeatSlice();
  });

  /* ---------------------------------------------------------- comparison */
  var sel = document.getElementById('cmpsel');
  var chart = null, current = P.variants.length ? P.variants[0].i : null;
  var SEL_CAP = 500;

  function selOption(v){
    var o = document.createElement('option');
    o.value = v.i;
    o.textContent = v.name + (v.ok ? '' : ' (not compared)') + ' · ' + v.lab;
    return o;
  }

  /* Follows the filter instead of listing every construct. A native select with
     ten thousand options is not a control anyone can find a construct in, and
     the filter box above already governs the map and the table, so making it
     govern this too is one search instead of two.
     Built from `list`, not `order`: `order` drops the records that could not be
     compared, and those are exactly the ones worth selecting to find out why -
     draw() has a branch that explains it. */
  function syncSel(){
    var frag = document.createDocumentFragment(), has = false, k;
    for (k = 0; k < list.length && k < SEL_CAP; k++){
      frag.appendChild(selOption(list[k]));
      if (list[k].i === current) has = true;
    }
    // Pin the plotted construct when the filter excludes it, or the assignment
    // at the end silently fails and the select shows one construct while the
    // chart plots another.
    if (!has && current !== null && BY[current]) frag.insertBefore(selOption(BY[current]), frag.firstChild);
    if (list.length > SEL_CAP){
      var more = document.createElement('option');
      more.disabled = true;
      more.textContent = '\u2026 ' + (list.length - SEL_CAP) + ' more, narrow the filter above';
      frag.appendChild(more);
    }
    sel.replaceChildren(frag);
    if (current !== null) sel.value = String(current);
  }

  // O(1). This is called from draw() AND from the diffBands plugin below, which
  // Chart.js runs on every chart render, so at 10000 constructs the old linear
  // scan ran ten thousand comparisons per tooltip frame.
  function byIndex(i){ return BY[i] || null; }

  // Bands mark where the two SEQUENCES differ. Deletions are drawn grey and
  // substitutions in the track colour, so the eye can tell "this residue is
  // different" from "this residue is gone" without reading the table.
  var diffBands = {
    id: 'diffbands',
    beforeDatasetsDraw: function(c){
      var v = byIndex(current); if (!v) return;
      var xa = c.scales.x, ya = c.scales.y, ctx = c.ctx;
      var step = P.n > 1 ? (xa.getPixelForValue(1) - xa.getPixelForValue(0)) : 0;
      ctx.save();
      v.marks.forEach(function(m){
        var x1 = xa.getPixelForValue(m[0] - 1) - step / 2;
        var x2 = xa.getPixelForValue(m[1] - 1) + step / 2;
        ctx.fillStyle = m[2] === 1 ? '#7c8794' : (m[2] === 2 ? '#009e73' : '#d55e00');
        ctx.globalAlpha = m[2] === 1 ? 0.16 : 0.22;
        ctx.fillRect(Math.max(xa.left, x1), ya.top,
                     Math.max(2, Math.min(xa.right, x2) - Math.max(xa.left, x1)), ya.bottom - ya.top);
      });
      ctx.restore();
    }
  };

  // Whether a construct CROSSES the threshold is the question the segment
  // verdicts answer in words; drawing the line says it in the same picture.
  // Omitted for a profile-only track, which has no calibrated threshold to draw.
  function thresholdRule(t){
    return { id: 'thr', afterDatasetsDraw: function(c){
      if (t.policy !== 'calls' || !t.threshold) return;
      var ya = c.scales.y, xa = c.scales.x, ctx = c.ctx;
      var y = ya.getPixelForValue(t.threshold);
      if (y < ya.top || y > ya.bottom) return;
      ctx.save();
      ctx.strokeStyle = t.colour; ctx.globalAlpha = 0.55;
      ctx.setLineDash([2, 4]); ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(xa.left, y); ctx.lineTo(xa.right, y); ctx.stroke();
      ctx.setLineDash([]); ctx.globalAlpha = 0.9;
      ctx.fillStyle = t.colour; ctx.font = '11px Inter, system-ui, sans-serif';
      ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
      ctx.fillText('threshold ' + t.threshold.toFixed(3), xa.right - 4, y - 2);
      ctx.restore();
    }};
  }

  function draw(){
    var v = byIndex(current); if (!v) return;
    var key = hmTrack, t = TR[key];
    if (typeof Chart === 'undefined'){
      document.getElementById('cmpchart').parentNode.innerHTML =
        '<div style="border:1px dashed #c3d2df;border-radius:8px;padding:20px;color:#5b6b7c;font-size:14px;'
        + 'height:100%;display:flex;align-items:center;justify-content:center;text-align:center">'
        + 'The plotting library could not be loaded, so this comparison chart is unavailable.<br>'
        + 'The difference map, the table and the downloads are unaffected.</div>';
      return;
    }
    var wt = t.score.map(function(x){ return x; });
    var d = v.ok ? dense(v, key) : null;
    var vs = d ? wt.map(function(x, i){ return d[i] === null ? null : +(x + d[i]).toFixed(4); }) : [];
    var labels = wt.map(function(_, i){ return i + 1; });

    if (chart) chart.destroy();
    chart = new Chart(document.getElementById('cmpchart'), {
      type: 'line',
      data: { labels: labels, datasets: [
        // The reference is dashed and mid-grey rather than pale: where the two
        // curves separate is exactly where the reader is looking, and a faint
        // line loses that contest against the coloured one drawn over it.
        { label: 'Reference', data: wt, borderColor: '#7f96ab', borderWidth: 1.6,
          pointRadius: 0, tension: 0.18, borderDash: [4, 3] },
        { label: v.name, data: vs, borderColor: t.colour, borderWidth: 1.8,
          pointRadius: 0, tension: 0.18, spanGaps: false },
        // Filled to its own zero, not drawn as a line: a difference that is zero
        // almost everywhere reads as a second baseline when it is a line, and
        // people take a horizontal rule across a plot for a threshold.
        { label: 'Difference', data: d || [], borderColor: 'rgba(15,44,67,.45)',
          backgroundColor: 'rgba(15,44,67,.22)', borderWidth: 0, fill: 'origin',
          pointRadius: 0, tension: 0.18, yAxisID: 'y2', spanGaps: false }
      ]},
      options: {
        responsive: true, maintainAspectRatio: false, animation: false,
        interaction: { mode: 'index', intersect: false },
        scales: {
          x: { title: { display: true, text: 'Reference residue' }, ticks: { maxTicksLimit: 14 } },
          y: { title: { display: true, text: t.label } },
          y2: { position: 'right', title: { display: true, text: 'Difference' },
                grid: { drawOnChartArea: false } }
        },
        plugins: {
          legend: { position: 'top' },
          tooltip: { callbacks: { title: function(items){
            var i = items[0].dataIndex;
            return 'Reference ' + P.sequence[i] + (i + 1);
          }}}
        }
      },
      plugins: [diffBands, thresholdRule(t)]
    });

    var note = document.getElementById('cmpnote');
    if (!v.ok){
      note.innerHTML = '<p class="muted">This record was not compared: ' + v.reason + '.</p>';
    } else {
      var s = v.t[key];
      var bits = [];
      if (!s){ bits.push('This track is not reported for this construct.'); }
      else {
        bits.push('<strong>' + (P.verdicts[s.v] || {label:s.v}).label + '.</strong>');
        // In peptide mode the meaningful number is the whole-peptide score, not
        // the largest per-residue move: below the peptide boundary the tracks
        // report one score for the whole input and never localise inside it.
        if (P.peptide && s.pv !== undefined){
          bits.push('Whole-peptide score ' + s.pv.toFixed(3) + ' against the reference\'s '
                  + (TR[key].peptide === null ? '-' : (+TR[key].peptide).toFixed(3))
                  + ', a change of ' + fmt(s.pd) + '. The threshold is ' + TR[key].threshold.toFixed(3) + '.');
        } else if (s.m) bits.push('Largest score change ' + fmt(s.m) + ' at reference position ' + s.p + '.');
        else bits.push('The profile is identical to the reference everywhere they share a residue.');
        if (s.g) bits.push(s.g + ' segment' + (s.g === 1 ? '' : 's') + ' called here that the reference does not have.');
        if (s.l) bits.push(s.l + ' reference segment' + (s.l === 1 ? '' : 's') + ' not called in this construct.');
        if (s.s) bits.push(s.s + ' segment boundary change' + (s.s === 1 ? '' : 's') + '.');
        if (s.o) bits.push(s.o + ' reference segment' + (s.o === 1 ? '' : 's') + ' lie outside the stretch this construct covers, so they are not counted as lost.');
        if (s.ins) bits.push(s.ins + ' segment' + (s.ins === 1 ? '' : 's') + ' called inside inserted residues, which have no reference position and so are not in the chart.');
      }
      note.innerHTML = '<p class="muted" style="margin:0">' + v.lab + ' · ' + Math.round(v.id * 1000) / 10
        + '% identity over the residues they share · ' + Math.round(v.cov * 1000) / 10
        + '% of the reference covered</p><p style="margin:8px 0 0">' + bits.join(' ') + '</p>';
    }
    document.getElementById('cmpopen').href = '?job=' + P.job + '&seq=' + v.i;
    document.getElementById('cmpcsv').href = '?job=' + P.job + '&dl=csv&seq=' + v.i;
  }

  function select(i){
    current = i;
    sel.value = String(i);
    draw();
    // Only pull the page to the chart when the chart is not already in view.
    // The table has its own scroll box now, so an unconditional scroll would
    // yank the reader away from row 4000 every time they clicked it.
    var cr = document.getElementById('cmpchart').getBoundingClientRect();
    var vh = window.innerHeight || document.documentElement.clientHeight;
    if (cr.top > vh * 0.85 || cr.bottom < vh * 0.15)
      document.getElementById('cmpsel').scrollIntoView({ behavior: 'smooth', block: 'center' });
  }
  sel.addEventListener('change', function(){ current = +this.value; draw(); });
  document.getElementById('hmtrack').addEventListener('change', draw);

  /* --------------------------------------------------------------- table */
  var tbody = document.querySelector('#ptable tbody');
  var tscroll = document.getElementById('ptscroll');
  var keys = P.tracks.map(function(t){ return t.key; });
  var COLS = 6 + keys.length;
  var list = P.variants.slice();     // filtered + sorted; read by syncSel()
  var TR_H = 38;                     // measured at init, not guessed
  var T_OVERSCAN = 22;
  var tfirst = 0, tlast = 0, traf = 0, tdirty = true;
  var sortCache = {};
  var rev = false;
  var lastQ = null, lastMode = null, lastRev = null;

  function esc(s){
    return String(s).replace(/[&<>"]/g, function(c){
      return { '&':'&amp;', '<':'&lt;', '>':'&gt;', '"':'&quot;' }[c];
    });
  }

  function rowHtml(v){
    var html = '<tr data-i="' + v.i + '" style="cursor:pointer">'
       + '<td>' + (v.i + 1) + '</td>'
       + '<td>' + esc(v.name) + '</td>'
       + '<td>' + v.n + '</td>'
       + '<td>' + (v.id === null ? '-' : (Math.round(v.id * 1000) / 10) + '%') + '</td>'
       + '<td>' + (v.cov === null ? '-' : (Math.round(v.cov * 1000) / 10) + '%') + '</td>'
       + '<td class="mono diff" style="font-size:12.5px" title="' + esc(v.lab) + '">' + esc(v.lab) + '</td>';
    if (!v.ok){
      html += '<td colspan="' + keys.length + '" class="muted">not compared: ' + esc(v.reason) + '</td>';
    } else {
      keys.forEach(function(k){
        var st = v.t[k];
        if (!st){ html += '<td class="muted">-</td>'; return; }
        // A track that cannot be read at this length gets no number under its
        // chip: the raw difference is still in the JSON, but printing it here
        // would look like a reading from a track that just said it has none.
        var sub = st.v === 'unavailable' ? ''
                : (P.peptide && st.pd !== undefined) ? (st.pd ? fmt(st.pd) + ' peptide score' : '')
                : (st.m ? fmt(st.m) + ' at ' + st.p : '');
        // Inline, not a block underneath: every row has to be exactly one line
        // high or the spacer arithmetic below drifts out of step with reality.
        html += '<td>' + chip(st.v)
             + (sub ? '<span class="muted" style="margin-left:6px">' + sub + '</span>' : '') + '</td>';
      });
    }
    return html + '</tr>';
  }

  /* Filter and sort. Sorting is cached per mode over the FULL list and the
     filter is applied afterwards, which is valid because Array#sort has been
     stable since ES2019: filtering preserves relative order, so
     filter(sort(X)) and sort(filter(X)) agree. That turns a keystroke into one
     linear scan instead of a re-sort of ten thousand records. */
  /* The comparator for each mode, in its natural direction. Kept as one lookup
     so reversing is negation of the same function rather than a second, subtly
     different comparator per mode. */
  var CMP = {
    effect: function(a, b){ return (b.rank - a.rank) || (b.md - a.md); },
    delta:  function(a, b){ return b.md - a.md; },
    name:   function(a, b){ return COLL.compare(a.name, b.name); },
    len:    function(a, b){ return b.n - a.n; }
  };

  function computeList(){
    var q = document.getElementById('pfilter').value.trim().toLowerCase();
    var mode = document.getElementById('psort').value;
    if (q === lastQ && mode === lastMode && rev === lastRev) return false;
    lastQ = q; lastMode = mode; lastRev = rev;

    // Cached per mode AND direction. Reversing the cached array instead would
    // also reverse tied records against each other, so a run of equal-length
    // constructs would shuffle for no reason the reader can see; negating the
    // comparator leaves ties in file order in both directions, because the sort
    // is stable and a negated 0 is still 0.
    var ck = mode + (rev ? '|r' : '');
    var base = sortCache[ck];
    if (!base){
      base = P.variants.slice();
      var cmp = CMP[mode];
      // 'file' has no comparator: it IS the input order, and reversed it is the
      // input order backwards, which a stable sort cannot express as a compare.
      if (!cmp){ if (rev) base.reverse(); }
      else base.sort(rev ? function(a, b){ return -cmp(a, b); } : cmp);
      sortCache[ck] = base;
    }
    list = q ? base.filter(function(v){
      return v._lc.indexOf(q) >= 0 || v._lclab.indexOf(q) >= 0;
    }) : base.slice();

    document.getElementById('pcount').textContent =
      list.length + ' of ' + P.variants.length + ' constructs shown';

    // The map follows the table, so sorting by effect puts the movers at the top
    // of both and the two views never disagree about what row 1 is.
    order = list.filter(function(v){ return v.ok; });
    syncSel();
    return true;
  }

  /* Windowed tbody: the rows near the viewport, between two spacer rows whose
     heights stand in for everything above and below. */
  function paintTableSlice(){
    var N = list.length;
    var st = tscroll.scrollTop, vh = tscroll.clientHeight || 560;
    var first = Math.max(0, Math.floor(st / TR_H) - T_OVERSCAN);
    var last = Math.min(N, Math.ceil((st + vh) / TR_H) + T_OVERSCAN);
    if (!tdirty && first === tfirst && last === tlast) return;
    tfirst = first; tlast = last; tdirty = false;

    var html = '';
    if (first > 0)
      html += '<tr class="vspace"><td colspan="' + COLS + '" style="height:' + (first * TR_H) + 'px"></td></tr>';
    for (var k = first; k < last; k++) html += rowHtml(list[k]);
    if (last < N)
      html += '<tr class="vspace"><td colspan="' + COLS + '" style="height:' + ((N - last) * TR_H) + 'px"></td></tr>';
    tbody.innerHTML = html;
  }

  function tOnScroll(){
    if (traf) return;
    traf = requestAnimationFrame(function(){ traf = 0; paintTableSlice(); });
  }
  tscroll.addEventListener('scroll', tOnScroll, { passive: true });

  /* Measure one real row rather than trusting a constant, so a font fallback or
     a browser zoom cannot put the spacer arithmetic out of step. */
  function measureRowH(){
    if (!P.variants.length) return;
    tbody.innerHTML = rowHtml(P.variants[0]);
    var el = tbody.firstElementChild;
    if (el){
      var h = el.getBoundingClientRect().height;
      if (h > 4) TR_H = Math.round(h);
    }
    tbody.innerHTML = '';
  }

  function renderAll(){
    var changed = computeList();
    if (changed){
      // A new filter or a new sort is a different list; keeping the old offset
      // would land the reader at an unrelated place in both views.
      tscroll.scrollTop = 0;
      hmwrap.scrollTop = 0;
      tdirty = true;
    }
    paintTableSlice();
    layoutHeat();
    paintHeatSlice();
  }

  function debounce(fn, ms){
    var t = 0;
    return function(){
      var a = arguments, self = this;
      clearTimeout(t);
      t = setTimeout(function(){ fn.apply(self, a); }, ms);
    };
  }

  tbody.addEventListener('click', function(ev){
    var tr = ev.target.closest('tr');
    if (tr && tr.dataset.i) select(+tr.dataset.i);
  });
  // Typing is debounced; a select change is one deliberate act and is not.
  document.getElementById('pfilter').addEventListener('input', debounce(renderAll, 150));
  document.getElementById('psort').addEventListener('change', renderAll);
  document.getElementById('prev').addEventListener('click', function(){
    rev = !rev;
    this.setAttribute('aria-pressed', rev ? 'true' : 'false');
    // The arrow reports the direction, so the current order is readable from the
    // control itself rather than only from the rows.
    document.getElementById('prevglyph').innerHTML = rev ? '&uarr;' : '&darr;';
    this.title = rev ? 'Sort order reversed, click to restore' : 'Reverse the sort order';
    renderAll();
  });

  window.addEventListener('resize', debounce(function(){
    measureRowH();
    tdirty = true;
    paintTableSlice();
    layoutHeat();
    paintHeatSlice();
  }, 120));

  // Only tall panels get their own scroll box; a short one keeps flowing in the
  // page exactly as before, and the virtualiser runs as a no-op over it.
  if (P.variants.length > 60) tscroll.style.maxHeight = '560px';
  measureRowH();
  renderAll();
  draw();
})();
</script>
<?php endif; ?>

<?php if ($data): ?>
<?php
  $n    = (int)$data['n'];
  $seq  = (string)$data['sequence'];
  $filt = filtered_tracks($data);
  $minLen = $filt[array_key_first($filt)]['min_len'];
  $counts = [];
  foreach (TRACKS as $k => $t) {
      $c = 0;
      foreach ($filt[$k]['kept'] as $r) $c += (int)$r[1] - (int)$r[0] + 1;
      $counts[$k] = $c;
  }
  $totalShort = array_sum(array_map(fn($f) => count($f['dropped']), $filt));
  // A construct opened out of a panel is the same report, with its downloads
  // pointing at the record rather than at a stored single result.
  $dlSeq = $panelSeq !== null ? '&amp;seq=' . $panelSeq : '';
  // Tracks with real numeric data. An unavailable evolutionary track has no
  // score to chart/underline/shade-select — its explanation lives in the tab
  // panel below, not in these data-driven widgets.
  $chartTracks = array_filter(TRACKS, fn($k) => track_unavailable($k, $data) === null, ARRAY_FILTER_USE_KEY);
  $peptideMode = peptide_mode($data);
?>
<div class="card">
  <div class="row" style="justify-content:space-between;align-items:baseline">
    <div>
      <label style="margin:0">Result</label>
      <p class="muted" style="margin:2px 0 0">
        <?= $data['label'] ? $h($data['label']) . ' · ' : '' ?><?= $n ?> residues · window <?= (int)$data['window'] ?><?= $peptideMode ? ' · scored as a whole peptide' : '' ?>
        <?= $data['acc'] ? ' · ' . $h($data['acc']) : '' ?>
        <?php if ($panelSeq !== null): ?>
          · <?= $panelSeq === 0 ? 'the reference of a construct panel' : 'record ' . ($panelSeq + 1) . ' of a construct panel' ?>
          · <a href="?job=<?= $h($jobId) ?>">back to the panel</a>
        <?php endif; ?>
      </p>
    </div>
    <div style="flex:0 0 auto">
      <a class="btn sec" href="?job=<?= $h($jobId) ?>&amp;dl=csv<?= $dlSeq ?>">Download CSV</a>
      <a class="btn sec" href="?job=<?= $h($jobId) ?>&amp;dl=json<?= $dlSeq ?>">Download JSON</a>
    </div>
  </div>

  <div class="verdict" style="margin-top:18px">
    <?php foreach (TRACKS as $k => $t):
      $why  = track_unavailable($k, $data);
      $prof = $why ? null : track_profile_only($k, $data);
      $nk   = ($why || $prof) ? 0 : count($filt[$k]['kept']); ?>
      <div<?= $nk ? '' : ' class="none"' ?>>
        <div class="k"><i style="background:<?= $h($t['colour']) ?>"></i><?= $h($t['label']) ?></div>
        <?php if ($prof): ?>
          <b><?= $h($prof['head']) ?></b>
          <div class="sub"><?= $h($prof['why']) ?></div>
        <?php elseif ($why): ?>
          <b><?= $h($why['head']) ?></b>
          <div class="sub"><?= $h($why['why']) ?></div>
        <?php elseif ($peptideMode):
          $ps = peptide_score($k, $data); $th = (float)($data[$t['thresh']] ?? 0); ?>
          <b><?= $ps === null ? '-' : ($ps > $th ? 'Above threshold' : 'Below threshold') ?></b>
          <div class="sub">
            <?php if ($ps !== null): ?>
              whole-peptide score <?= number_format($ps, 3) ?> (threshold <?= number_format($th, 3) ?>)
            <?php endif; ?>
          </div>
        <?php else: ?>
        <b><?= $nk ?> segment<?= $nk === 1 ? '' : 's' ?></b>
        <div class="sub">
          <?php if ($nk): ?>
            <?= $counts[$k] ?> of <?= $n ?> residues (<?= number_format(100 * $counts[$k] / $n, 1) ?>%)
          <?php else: ?>
            none above threshold for <?= $minLen ?>+ residues
          <?php endif; ?>
          <?php if ($filt[$k]['dropped']): ?><br>+ <?= count($filt[$k]['dropped']) ?> short run<?= count($filt[$k]['dropped']) === 1 ? '' : 's' ?><?php endif; ?>
        </div>
        <?php endif; ?>
      </div>
    <?php endforeach; ?>
  </div>
</div>

<div class="card">
  <label>Per-residue profile</label>
  <p class="muted" style="margin:0 0 10px">Click a track in the legend to show or hide it. Shaded bands mark the
    residues a track implicates: a score belongs to the smoothing window centred on that residue, so the band covers
    the whole window, not just its centre. The darker tone marks residues covered by more than one window, the lighter
    one residues reached by a single window. Grey bands are crossings too short to be called.</p>
  <div style="position:relative;height:330px"><canvas id="chart"></canvas></div>
  <div style="margin-top:10px">
    <label for="bandsel" style="display:inline;margin-right:8px">Shade regions for</label>
    <select id="bandsel" style="width:auto;display:inline-block">
      <?php foreach ($chartTracks as $k => $t): ?><option value="<?= $h($k) ?>"><?= $h($t['label']) ?></option><?php endforeach; ?>
      <option value="none">none</option>
    </select>
  </div>
</div>

<div class="card">
  <label>Sequence ribbon</label>
  <p class="muted" style="margin:0 0 10px">Each residue is underlined by the tracks that call it. Overlapping calls stack as multiple underlines.</p>
  <div class="ribbon" id="ribbon"></div>
  <p style="margin-top:12px">
    <?php foreach ($chartTracks as $k => $t): ?>
      <span class="muted" style="margin-right:16px"><span class="sw" style="background:<?= $h($t['colour']) ?>"></span><?= $h($t['label']) ?></span>
    <?php endforeach; ?>
  </p>
</div>

<div class="card">
  <h2>Predicted segments<small>positions are 1-based and inclusive</small></h2>
  <?php
    /* Open the first track that actually HAS segments. Always defaulting to the
       first track showed an empty panel whenever amyloid found nothing, which
       made a page with real results elsewhere look like it had none. */
    $defaultTrack = array_key_first(TRACKS);
    foreach (TRACKS as $k => $t) {
        if ($peptideMode ? track_unavailable($k, $data) === null : (bool)$filt[$k]['kept']) { $defaultTrack = $k; break; }
    }
  ?>
  <div class="ttabs" role="tablist" id="tracktabs">
    <?php foreach (TRACKS as $k => $t):
      $why  = track_unavailable($k, $data);
      $prof = $why ? null : track_profile_only($k, $data);
      $nk   = ($why || $prof) ? 0 : count($filt[$k]['kept']); ?>
      <button type="button" role="tab" data-track="<?= $h($k) ?>"
              class="<?= $nk ? '' : 'empty' ?>" aria-selected="<?= $k === $defaultTrack ? 'true' : 'false' ?>"
              <?= $why ? 'title="' . $h($why['head'] . ': ' . $why['why']) . '"' : '' ?>>
        <i style="background:<?= $h($t['colour']) ?>"></i><?= $h($t['label']) ?>
        <span class="cnt"><?= ($why || $prof) ? '-' : ($peptideMode ? number_format((float)peptide_score($k, $data), 2) : $nk) ?></span>
      </button>
    <?php endforeach; ?>
  </div>
  <div class="tpanel">
<?php foreach (TRACKS as $k => $t):
        $why  = track_unavailable($k, $data);
        $prof = $why ? null : track_profile_only($k, $data);
        $kept = ($why || $prof) ? [] : $filt[$k]['kept'];
        $short = ($why || $prof) ? [] : $filt[$k]['dropped']; ?>
<div class="tpane" id="tp-<?= $h($k) ?>"<?= $k === $defaultTrack ? '' : ' hidden' ?>>
  <?php
    /* Segments and short runs are rendered as two SEPARATE blocks. Mixing them in
       one table produced a contradiction: a "nothing reached the minimum" row
       immediately followed by rows of numbers, which reads as though results were
       being shown and withheld at the same time. */
    $rowsFor = function (array $regs, bool $grey) use ($data, $t, $seq, $h) {
        $out = '';
        foreach ($regs as $i => $r) {
            $a = (int)$r[0]; $b = (int)$r[1];
            $slice = array_slice($data[$t['score']], $a - 1, $b - $a + 1);
            $peak  = $slice ? max(array_map('floatval', $slice)) : 0;
            $out .= '<tr' . ($grey ? ' style="color:#98a2ad"' : '') . '>'
                  . '<td>' . ($grey ? '-' : $i + 1) . '</td>'
                  . '<td>' . $a . '</td><td>' . $b . '</td><td>' . ($b - $a + 1) . '</td>'
                  . '<td>' . number_format($peak, 3) . '</td>'
                  . '<td style="font-family:ui-monospace,Menlo,monospace">'
                  . $h(substr($seq, $a - 1, $b - $a + 1)) . '</td></tr>';
        }
        return $out;
    };
    $head = '<thead><tr><th>#</th><th>Start</th><th>End</th><th>Length</th><th>Peak score</th><th>Sequence</th></tr></thead>';
  ?>

  <?php if ($prof):
    $peaks = top_peaks($data[$t['score']] ?? [], (int)$data['window'], 5); ?>
    <p class="muted" style="margin:6px 0 0"><?= $h($prof['explain']) ?></p>
    <?php if ($peaks): ?>
      <table style="margin-top:10px"><thead><tr><th>Rank</th><th>Start</th><th>End</th>
        <th>Length</th><th>Peak score</th><th>Sequence</th></tr></thead><tbody>
      <?php foreach ($peaks as $i => $pk):
              $a = (int)$pk[0]; $b = (int)$pk[1]; ?>
        <tr><td><?= $i + 1 ?></td><td><?= $a ?></td><td><?= $b ?></td><td><?= $b - $a + 1 ?></td>
            <td><?= number_format((float)$pk[2], 3) ?></td>
            <td style="font-family:ui-monospace,Menlo,monospace"><?= $h(substr($seq, $a - 1, $b - $a + 1)) ?></td></tr>
      <?php endforeach; ?>
      </tbody></table>
      <p class="muted" style="margin:8px 0 0">Ranked by this protein's own profile, highest first, one
        smoothing window each. Positions are 1-based and inclusive. These are not segment calls: no
        threshold is applied on this track at this length, and a lower-ranked peak is not thereby negative.</p>
    <?php endif; ?>
  <?php elseif ($why): ?>
    <p class="muted" style="margin:6px 0 0"><?= $h($why['explain']) ?></p>
  <?php elseif ($peptideMode):
    $ps = peptide_score($k, $data); $th = (float)($data[$t['thresh']] ?? 0); ?>
    <p style="margin:6px 0 0">Whole-peptide score <strong><?= number_format((float)$ps, 3) ?></strong>
      against a threshold of <?= number_format($th, 3) ?>:
      <strong><?= $ps > $th ? 'above' : 'below' ?></strong>.</p>
    <p class="muted" style="margin:8px 0 0">At <?= $n ?> residues this input is scored as a single peptide rather
      than searched for segments: a segment would have to span at least <?= $minLen ?> residues, so localising one
      inside a sequence this short would claim a resolution the model does not have. This is the readout the track
      was fitted and validated on, since WaltzDB entries carry whole-peptide labels. The per-residue profile above is
      unchanged, and the raw regions are still in the CSV and JSON downloads.</p>
  <?php elseif ($kept): ?>
    <table><?= $head ?><tbody><?= $rowsFor($kept, false) ?></tbody></table>
    <p class="muted" style="margin:8px 0 0">Positions are 1-based and inclusive.</p>
  <?php elseif ($short): ?>
    <p class="muted" style="margin:6px 0 0">No segments called. Every threshold crossing on this track was
      shorter than <?= $minLen ?> residues, see below.</p>
  <?php else: ?>
    <p class="muted" style="margin:6px 0 0">No residues above the threshold for this track.</p>
  <?php endif; ?>

  <?php if ($short && !$peptideMode): ?>
    <details<?= $kept ? '' : ' open' ?> style="margin-top:12px">
      <summary><?= count($short) ?> short run<?= count($short) === 1 ? '' : 's' ?> below the
        <?= $minLen ?>-residue minimum, <strong>not</strong> called as segments</summary>
      <p class="muted" style="margin:8px 0">These residues are above the threshold but span too few positions to be
        a core. They are listed for transparency only; the raw profile above is unfiltered.</p>
      <table><?= $head ?><tbody><?= $rowsFor($short, true) ?></tbody></table>
    </details>
  <?php endif; ?>
</div>
<?php endforeach; ?>
  </div>
</div>
<script>
(function(){
  var tabs = document.querySelectorAll('#tracktabs button');
  tabs.forEach(function(b){
    b.addEventListener('click', function(){
      tabs.forEach(function(x){ x.setAttribute('aria-selected', String(x === b)); });
      document.querySelectorAll('.tpane').forEach(function(p){
        p.hidden = (p.id !== 'tp-' + b.dataset.track);
      });
    });
  });
})();
</script>

<script id="champ-data" type="application/json"><?= json_encode([
    'n' => $n, 'sequence' => $seq,
    // `score` is the RAW per-residue profile; only the region CALLS are filtered.
    'tracks' => array_map(fn($k, $t) => [
        'key' => $k, 'label' => $t['label'], 'colour' => $t['colour'],
        'score' => array_map('floatval', $data[$t['score']] ?? []),
        'regions' => $filt[$k]['kept'],
        'short_runs' => $filt[$k]['dropped'],
        'threshold' => (float)($data[$t['thresh']] ?? 0),
        'window' => $k === 'evolutionary' ? EVO_WINDOW : (int)$data['window'],
    ], array_keys($chartTracks), array_values($chartTracks)),
], JSON_UNESCAPED_SLASHES) ?></script>
<script>
(function(){
  var D = JSON.parse(document.getElementById('champ-data').textContent);
  var labels = Array.from({length: D.n}, function(_, i){ return i + 1; });

  // If the CDN is blocked, offline, or the SRI hash ever stops matching, the
  // browser drops the script without a visible error and the plot is just an
  // empty box. Say so explicitly instead -- the tables, ribbon and downloads
  // below are all server-rendered and remain usable.
  if (typeof Chart === 'undefined') {
    var box = document.getElementById('chart').parentNode;
    box.innerHTML = '<div style="border:1px dashed #c3d2df;border-radius:8px;padding:20px;color:#5b6b7c;'
      + 'font-size:14px;height:100%;display:flex;align-items:center;justify-content:center;text-align:center">'
      + 'The plotting library could not be loaded from the CDN, so the interactive profile is unavailable.<br>'
      + 'The region tables, sequence ribbon and CSV/JSON downloads below are unaffected.</div>';
    return;
  }

  // Region bands are drawn behind the lines by a tiny plugin, so the shaded
  // area always tracks whichever track the user selects below the chart.
  //
  // What gets shaded is the WINDOW FOOTPRINT, not the bare above-threshold
  // residues. The profile is a windowed mean, so a call at residue i is a
  // statement about [i-half, i+half]: shading only i understates which part of
  // the sequence the score actually came from, and at window 7 that is a
  // six-residue error at each end of every band. Terminal windows are truncated
  // rather than dropped by the core, so the footprint is clamped the same way.
  //
  // Depth = how many above-threshold windows cover a residue, built with a
  // difference array so a 20000-residue sequence costs one pass, not one pass
  // per call. Two tones: residues reached by a single window are the fringe that
  // one borderline centre can produce on its own, residues under two or more are
  // corroborated by overlapping windows. The old single 0.13 tint could not
  // show that distinction and was too faint to read against the plot lines.
  var bandTrack = D.tracks.length ? D.tracks[0].key : 'none';

  function depths(runs, half, n){
    var diff = new Int32Array(n + 2);
    (runs || []).forEach(function(r){
      for (var i = r[0]; i <= r[1]; i++){
        diff[Math.max(1, i - half)] += 1;
        diff[Math.min(n, i + half) + 1] -= 1;
      }
    });
    var out = new Int32Array(n + 2), acc = 0;
    for (var x = 1; x <= n; x++){ acc += diff[x]; out[x] = acc; }
    return out;
  }

  // Paint every maximal run of residues sharing a class in one rect: adjacent
  // fills of the same translucent colour would otherwise seam at every residue
  // boundary and read as stripes.
  function paintRuns(ctx, xa, ya, n, classOf, styleOf){
    var step = n > 1 ? (xa.getPixelForValue(1) - xa.getPixelForValue(0)) : (xa.right - xa.left);
    var start = 0, cls = 0;
    function flush(end){
      if (!cls) return;
      var st = styleOf(cls);
      if (!st) return;
      var x1 = Math.max(xa.left, xa.getPixelForValue(start - 1) - step / 2);
      var x2 = Math.min(xa.right, xa.getPixelForValue(end - 1) + step / 2);
      ctx.fillStyle = st.colour; ctx.globalAlpha = st.alpha;
      ctx.fillRect(x1, ya.top, Math.max(1, x2 - x1), ya.bottom - ya.top);
    }
    for (var x = 1; x <= n; x++){
      var c = classOf(x);
      if (c !== cls){ flush(x - 1); cls = c; start = x; }
    }
    flush(n);
  }

  var bands = {
    id: 'bands',
    beforeDatasetsDraw: function(c){
      if (bandTrack === 'none') return;
      var t = D.tracks.find(function(x){ return x.key === bandTrack; });
      if (!t) return;
      var xa = c.scales.x, ya = c.scales.y, ctx = c.ctx, n = D.n;
      var half = Math.floor((t.window || 5) / 2);
      var call = depths(t.regions, half, n);
      var shortd = depths(t.short_runs, half, n);
      ctx.save();
      // Short runs first and only where nothing was called, so a filtered
      // crossing stays visible without tinting a real call grey.
      paintRuns(ctx, xa, ya, n,
        function(x){ return (!call[x] && shortd[x]) ? 1 : 0; },
        function(){ return { colour: '#7c8794', alpha: 0.16 }; });
      paintRuns(ctx, xa, ya, n,
        function(x){ return call[x] ? (call[x] > 1 ? 2 : 1) : 0; },
        function(cls){ return { colour: t.colour, alpha: cls === 2 ? 0.30 : 0.14 }; });
      ctx.restore();
    }
  };

  new Chart(document.getElementById('chart'), {
    type: 'line',
    data: { labels: labels, datasets: D.tracks.map(function(t){
      return { label: t.label, data: t.score, borderColor: t.colour, backgroundColor: t.colour,
               borderWidth: 1.8, pointRadius: 0, tension: 0.18, hidden: false };
    })},
    options: {
      responsive: true, maintainAspectRatio: false, animation: false,
      interaction: { mode: 'index', intersect: false },
      scales: {
        x: { title: { display: true, text: 'Residue' },
             ticks: { maxTicksLimit: 14, callback: function(v){ return this.getLabelForValue(v); } } },
        y: { title: { display: true, text: 'Score' } }
      },
      plugins: {
        legend: { position: 'top' },
        tooltip: { callbacks: { title: function(items){
          var i = items[0].dataIndex;
          return 'Residue ' + (i + 1) + '  (' + D.sequence[i] + ')';
        }}}
      }
    },
    plugins: [bands]
  });

  var sel = document.getElementById('bandsel');
  if (sel) { sel.value = bandTrack; sel.addEventListener('change', function(){
    bandTrack = sel.value; Chart.getChart('chart').update();
  }); }

  // Ribbon: one <i> per residue, underlined once per track that calls it.
  var marks = D.tracks.map(function(t){
    var m = new Uint8Array(D.n);
    t.regions.forEach(function(r){ for (var i = r[0] - 1; i <= r[1] - 1; i++) if (i >= 0 && i < D.n) m[i] = 1; });
    return { colour: t.colour, mask: m };
  });
  var out = '';
  for (var i = 0; i < D.n; i++) {
    var hits = marks.filter(function(m){ return m.mask[i]; });
    if (!hits.length) { out += '<i>' + D.sequence[i] + '</i>'; continue; }
    var shadow = hits.map(function(m, k){ return '0 ' + (3 + k * 4) + 'px 0 0 ' + m.colour; }).join(',');
    out += '<i style="box-shadow:' + shadow + '">' + D.sequence[i] + '</i>';
  }
  document.getElementById('ribbon').innerHTML = out;
})();
</script>
<?php endif; ?>

<script>
(function(){
  // Scoped to the submit form, and a no-op when the form is absent.
  // On a result page the form is not rendered, so #source is null; the old
  // unscoped version both threw on it AND matched the track-tab strip, which
  // reuses the .tabs class, binding a throwing handler to every track tab.
  var form = document.getElementById('f');
  if (!form) return;
  var tabs = form.querySelectorAll('.tabs button'), src = document.getElementById('source');
  if (!src) return;
  function show(name){
    tabs.forEach(function(b){ b.setAttribute('aria-selected', String(b.dataset.src === name)); });
    document.querySelectorAll('[data-pane]').forEach(function(p){ p.hidden = (p.dataset.pane !== name); });
    src.value = name;
  }
  tabs.forEach(function(b){ b.addEventListener('click', function(){ show(b.dataset.src); }); });
  show(src.value || 'paste');
  document.querySelectorAll('.ex').forEach(function(b){
    b.addEventListener('click', function(){
      show('paste');
      document.getElementById('seq').value = b.dataset.seq;
      document.getElementById('seq').focus();
    });
  });
})();
</script>

<?php if ($panel && $panelSeq === null): ?>
  <div class="card" style="text-align:center">
    <a class="btn" href="?" style="display:inline-block;text-decoration:none">Analyse another panel</a>
    <p class="muted" style="margin:10px 0 0">This panel stays reachable at its own link for 7 days.
      Bookmark the address bar if you want to come back to it.</p>
  </div>
<?php endif; ?>

<?php if ($data): ?>
  <div class="card" style="text-align:center">
    <?php if ($panelSeq !== null): ?>
      <a class="btn" href="?job=<?= $h($jobId) ?>" style="display:inline-block;text-decoration:none">Back to the construct panel</a>
    <?php else: ?>
      <a class="btn" href="?" style="display:inline-block;text-decoration:none">Analyse another sequence</a>
    <?php endif; ?>
    <p class="muted" style="margin:10px 0 0">This result stays reachable at its own link for 7 days.
      Bookmark the address bar if you want to come back to it.</p>
  </div>
<?php endif; ?>

</main>
<footer class="pt-footer">
  <div class="pt-foot-inner">
    <div class="pt-foot-grid">
      <div class="pt-foot-brand">
        <img src="/proteus_logo.png" alt="PROTEUS" />
        <p>CHAMP is a sequence-based multi-track predictor for amyloid-fibril cores, prion-aware
           aggregation and chameleon propensity. Part of PROTEUS, supported by the Lewis Lab at the
           University of Georgia.</p>
      </div>
      <div class="pt-foot-col">
        <h5>CHAMP</h5>
        <a href="/champ">Open CHAMP</a>
        <a href="/chamfinder">ChamFinder (single-track)</a>
        <a href="/#tools">All PROTEUS tools</a>
      </div>
      <div class="pt-foot-col">
        <h5>Resources</h5>
        <a href="/">PROTEUS home</a>
        <a href="https://lewis.uga.edu/" target="_blank" rel="noopener">Lewis Lab &#8599;</a>
        <a href="https://www.uga.edu/" target="_blank" rel="noopener">University of Georgia</a>
      </div>
    </div>
    <div class="pt-foot-bottom">
      <p>&copy; <?= date('Y') ?> PROTEUS &middot; <a href="https://lewis.uga.edu/" target="_blank" rel="noopener">Lewis Lab</a>, <a href="https://www.uga.edu/" target="_blank" rel="noopener">University of Georgia</a></p>
      <p>Results are kept for 7 days. Positions in tables and downloads are 1-based and inclusive.</p>
    </div>
  </div>
</footer>
<script>
/* Reflect PROTEUS researcher (user) + admin sign-in state in the header,
   mirroring the rest of the site. Root-absolute URLs. */
fetch('/api/whoami.php',{cache:'no-store'})
  .then(function(r){return r.ok?r.json():Promise.reject();})
  .then(function(w){
    var el=document.getElementById('pt-nav-login');
    if(el){
      if(w.authed){el.textContent='Admin Dashboard';el.href='/admin.php';el.style.display='inline-flex';}
      else if(w.campus){el.textContent='Admin Dashboard';el.href='/login.php';el.style.display='inline-flex';}
    }
    var us=document.getElementById('pt-nav-user');
    if(us){
      if(w.user&&w.user.name){us.textContent='My dashboard';us.href='/dashboard.php';}
      else{us.textContent='Sign in';us.href='/user_login.php';}
    }
  }).catch(function(){});
</script>
</body>
</html>
