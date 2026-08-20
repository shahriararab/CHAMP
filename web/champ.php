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

set_time_limit(60);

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

const MAX_UPLOAD   = 1048576;   // 1 MB; the residue cap bites first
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
   beta cores are multi-residue by definition. A run shorter than the smoothing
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
   scores 0.538 there against 0.829 for the raw beta channel and 0.832 for the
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

   The beta track is the case. Its threshold is calibrated on WaltzDB peptides
   (held-out MCC 0.491). At residue level in full-length proteins the same scale
   scores AUC 0.498 on AmyPro and 0.520 on CPAD-APR -- chance -- so there is no
   threshold to calibrate: forcing an MCC optimum on residue data sends every
   fold to 0.9058 with recall 0.003, which is a calibration failure rather than a
   calibration result. Rather than transport a peptide-calibrated decision
   boundary onto a task where the scale has no discriminative power, CHAMP
   reports the beta profile above the peptide boundary as a descriptive sequence
   property and makes no calls from it. */
function track_profile_only(string $key, array $d): ?array {
    if ($key === 'beta' && (int)($d['n'] ?? 0) >= V2_MIN_LEN) {
        return [
            'head'    => 'Profile only',
            'why'     => 'no calibrated threshold above ' . (V2_MIN_LEN - 1) . ' residues',
            'explain' => 'The β threshold is calibrated on peptides. On full-length '
                       . 'proteins this scale separates annotated aggregation-prone '
                       . 'residues at close to chance (AUC 0.50-0.52), so no threshold '
                       . 'can be calibrated for it here and none is applied. The curve '
                       . 'is still shown and the raw values are in the CSV and JSON '
                       . 'downloads - read it as a descriptive propensity along the '
                       . 'sequence, not as a set of predictions.',
        ];
    }
    return null;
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
                       . 'fewer it scores worse than the plain β scale and would under-call a genuine '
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
        'blurb'  => 'Segments predicted to form the cross-β core of an amyloid fibril. Driven by β-propensity and hydrophobicity; fitted on WaltzDB hexapeptides.',
    ],
    'v2' => [
        'label'  => 'Aggregation (prion-aware)',
        'score'  => 'v2_score',
        'region' => 'v2_regions',
        'thresh' => 'v2_threshold',
        'colour' => '#0072b2',   // Okabe-Ito blue
        // Domain of validity stated explicitly because it is NARROWER than the
        // label suggests: fitted on full-length AmyPro/CPAD-APR proteins, this
        // track is worse than the raw β scale on short peptides (AUC 0.54 vs
        // 0.83 on WaltzDB — see benchmark/LEVEL5_FIXED_MODEL.md) because its
        // largest weight is Q/N richness, which is anti-signal at peptide
        // length. Without this sentence, a peptide submission shows the
        // amyloid-fibril-core track firing and this one silent, which reads as
        // "amyloid core but not generally aggregation-prone" -- the opposite of
        // what is true (this track simply does not apply at that length).
        'blurb'  => 'General aggregation-prone regions in full-length proteins, including Q/N-rich prion-like domains that a pure β scale misses. Fitted on AmyPro/CPAD-APR (protein-level APR/prion regime). For a short peptide or hexapeptide, use the amyloid-fibril-core track above instead. Not validated at that length and reported as not applicable below ' . V2_MIN_LEN . ' residues.',
    ],
    'beta' => [
        'label'  => 'Classic β propensity',
        'score'  => 'beta_profile',
        'region' => 'beta_regions',
        'thresh' => 'beta_threshold',
        'colour' => '#009e73',   // Okabe-Ito bluish green
        'blurb'  => 'The original single-scale extended-structure (β) propensity, kept for continuity with earlier results.',
    ],
    'evolutionary' => [
        'label'  => 'Evolutionary (UniRef50)',
        'score'  => 'evolutionary_score',
        'region' => 'evolutionary_regions',
        'thresh' => 'evolutionary_threshold',
        'colour' => '#cc79a7',   // Okabe-Ito reddish purple
        'blurb'  => 'Adds a UniRef50 evolutionary profile (conservation + profile-averaged β/Q-N) to the five physicochemical channels. Only available for the 323 sequences used in the CHAMP benchmark: a live search against UniRef50 takes minutes, not seconds, so it cannot run per-request for an arbitrary sequence yet.',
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

/** Normalise pasted text / an uploaded file into a bare sequence. */
function parse_sequence(string $raw, ?string &$label): string {
    $raw = str_replace(["\r\n", "\r"], "\n", $raw);
    $raw = preg_replace('/^\xEF\xBB\xBF/', '', $raw);   // Word/Excel BOM

    $headers = [];
    $body    = [];
    foreach (explode("\n", $raw) as $line) {
        $line = trim($line);
        if ($line === '') continue;
        if ($line[0] === '>' || $line[0] === ';') { $headers[] = ltrim(substr($line, 1)); continue; }
        $body[] = $line;
    }
    if (count($headers) > 1) {
        throw new RuntimeException('That looks like a multi-sequence FASTA file. CHAMP analyses one sequence per run, so please submit a single record.');
    }
    if ($headers) $label = clip_utf8($headers[0], 120);

    $seq = strtoupper(preg_replace('/\s+/', '', implode('', $body)));
    // Residue numbering and a trailing stop are safe to drop; a GAP is not,
    // because removing it would silently renumber every residue after it.
    $seq = str_replace('*', '', preg_replace('/[0-9]/', '', $seq));

    if ($seq === '') throw new RuntimeException('No sequence was found in what you submitted.');
    if (strpbrk($seq, '-.') !== false) {
        throw new RuntimeException('That sequence contains alignment gaps ("-" or "."). Please submit an ungapped sequence, because removing the gaps here would renumber every residue after them.');
    }
    if (preg_match('/[^ACDEFGHIKLMNPQRSTVWY]/', $seq, $m)) {
        $ch = $m[0];
        $extra = in_array($ch, ['B', 'Z', 'X', 'J', 'U', 'O'], true)
            ? " CHAMP's scales are defined only for the standard 20 amino acids, so ambiguous or non-standard residues ($ch) cannot be scored."
            : '';
        throw new RuntimeException("Unexpected character '" . htmlspecialchars($ch, ENT_QUOTES) . "' in the sequence." . $extra);
    }
    if (strlen($seq) > MAX_LEN) {
        throw new RuntimeException('The sequence is ' . number_format(strlen($seq)) . ' residues long; the limit is ' . number_format(MAX_LEN) . '.');
    }
    return $seq;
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
    $desc  = [0 => ['pipe', 'r'], 1 => ['pipe', 'w'], 2 => ['pipe', 'w']];
    $cwd   = is_dir(JOBS_BASE) ? JOBS_BASE : sys_get_temp_dir();
    $proc  = proc_open([PYTHON, CORE], $desc, $pipes, $cwd, ['LC_ALL' => 'C.UTF-8']);
    if (!is_resource($proc)) throw new RuntimeException('The analysis engine could not be started.');

    fwrite($pipes[0], json_encode($request));
    fclose($pipes[0]);
    stream_set_blocking($pipes[1], false);
    stream_set_blocking($pipes[2], false);

    $out = $err = '';
    $deadline = microtime(true) + CORE_TIMEOUT;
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

    if ($timedOut) throw new RuntimeException('The analysis timed out. Please try a shorter sequence.');
    $data = json_decode($out, true);
    if (!is_array($data)) {
        error_log('champ: core rc=' . $rc . ' stderr=' . substr($err, 0, 500));
        throw new RuntimeException('The analysis engine did not return a usable result.');
    }
    if (isset($data['error'])) throw new RuntimeException((string)$data['error']);
    return $data;
}

/**
 * Best-effort run of the OPTIONAL evolutionary core. Unlike run_core(), this
 * NEVER throws: a missing interpreter, a missing champ_evolutionary.py, a
 * timeout, or a coverage miss are all just "this track is not available", not a
 * failure of the main analysis. The three primary tracks (amyloid/v2/beta) must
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

// ---- downloads ----
if (isset($_GET['dl'], $_GET['job'])) {
    $dir = job_dir((string)$_GET['job']);
    $raw = $dir ? @file_get_contents("$dir/result.json") : false;
    $d   = $raw ? json_decode($raw, true) : null;
    if (!is_array($d)) { http_response_code(404); exit('Not found'); }
    header('X-Content-Type-Options: nosniff');
    $stem = 'champ_' . substr((string)$_GET['job'], 0, 8);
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
                $applic[$k] = ['applicable' => true, 'thresholded' => false,
                               'status' => $po['head'], 'reason' => $po['why']];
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
        switch ($form['source']) {
            case 'file':
                if (!isset($_FILES['fasta']) || $_FILES['fasta']['error'] !== UPLOAD_ERR_OK) {
                    throw new RuntimeException('Please choose a sequence file to upload.');
                }
                if ($_FILES['fasta']['size'] <= 0 || $_FILES['fasta']['size'] > MAX_UPLOAD) {
                    throw new RuntimeException('The sequence file must be between 1 byte and 1 MB.');
                }
                $ext = strtolower(pathinfo($_FILES['fasta']['name'], PATHINFO_EXTENSION));
                if (!in_array($ext, ['fasta', 'fa', 'faa', 'fas', 'seq', 'txt'], true)) {
                    throw new RuntimeException('Only .fasta, .fa, .faa, .fas, .seq or .txt files are accepted.');
                }
                $raw = file_get_contents($_FILES['fasta']['tmp_name']);
                if ($raw === false) throw new RuntimeException('The uploaded file could not be read.');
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
    $raw   = $dir ? @file_get_contents("$dir/result.json") : false;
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
    else { $error = 'That result is no longer available. Results are kept for 7 days.'; $jobId = ''; }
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
<?php if (!$data): ?>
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
    <label for="fasta">FASTA file (single record, max 1 MB)</label>
    <input type="file" id="fasta" name="fasta" accept=".fasta,.fa,.faa,.fas,.seq,.txt">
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
<?php if ($data): ?>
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
  least the smoothing window (minimum <?= MIN_REGION_LEN ?> residues). Amyloid and β cores are multi-residue, so isolated
  single-residue crossings are smoothing artefacts. Shorter runs are still shown, greyed, and the raw per-residue
  profile is never filtered.</p>
  <details>
    <summary>Advanced / future: structural chameleon prediction (CSSP)</summary>
    <p class="muted">Predicting <em>which</em> conformation a chameleon segment adopts requires a 3D structure as
    input, not just a sequence. Sequence-only scores are mathematically capped at AUC 0.5 on that task. A
    structure-aware tab is planned; the tracks above are all sequence-based.</p>
  </details>
<?php if ($data): ?>
  </details>
<?php endif; ?>
</div>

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
      </p>
    </div>
    <div style="flex:0 0 auto">
      <a class="btn sec" href="?job=<?= $h($jobId) ?>&amp;dl=csv">Download CSV</a>
      <a class="btn sec" href="?job=<?= $h($jobId) ?>&amp;dl=json">Download JSON</a>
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

  <?php if ($prof): ?>
    <p class="muted" style="margin:6px 0 0"><?= $h($prof['explain']) ?></p>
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

<?php if ($data): ?>
  <div class="card" style="text-align:center">
    <a class="btn" href="?" style="display:inline-block;text-decoration:none">Analyse another sequence</a>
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
           aggregation and beta propensity. Part of PROTEUS, supported by the Lewis Lab at the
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
