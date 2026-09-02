<?php
/* Basic tests for the CHAMP backend: the FASTA parser, the accession
   validator, and the no-shell core wrapper.

   Run:  CHAMP_CORE=... CHAMP_PYTHON=... php tests/test_champ.php

   champ.php is a front controller, so including it also runs its routing. We
   include it under a GET with no parameters and swallow the rendered page; the
   functions are then available to test directly. */

$root = dirname(__DIR__);
putenv('CHAMP_JOBS_DIR=' . sys_get_temp_dir() . '/champ_test_jobs');
if (!getenv('CHAMP_CORE'))     putenv('CHAMP_CORE=' . $root . '/benchmark/chamfinder_v2.py');
if (!getenv('CHAMP_EVO_CORE')) putenv('CHAMP_EVO_CORE=' . $root . '/benchmark/champ_evolutionary.py');
if (!getenv('CHAMP_PANEL_CORE')) putenv('CHAMP_PANEL_CORE=' . $root . '/benchmark/champ_panel.py');
if (!getenv('CHAMP_PYTHON'))   putenv('CHAMP_PYTHON=' . (getenv('PYTHON') ?: 'python3'));

$_SERVER['REQUEST_METHOD'] = 'GET';
ob_start();
require $root . '/web/champ.php';
ob_end_clean();

$pass = 0; $fail = 0;
function ok(string $what, bool $cond, string $extra = '') {
    global $pass, $fail;
    if ($cond) { $pass++; printf("  ok   %s\n", $what); }
    else       { $fail++; printf("  FAIL %s %s\n", $what, $extra); }
}
function throws(string $what, callable $fn, string $needle = '') {
    global $pass, $fail;
    try { $fn(); $fail++; printf("  FAIL %s (no exception)\n", $what); }
    catch (Throwable $e) {
        if ($needle !== '' && stripos($e->getMessage(), $needle) === false) {
            $fail++; printf("  FAIL %s (wrong message: %s)\n", $what, $e->getMessage());
        } else { $pass++; printf("  ok   %s\n", $what); }
    }
}

echo "parse_sequence\n";
$label = null;
ok('plain sequence', parse_sequence("KLVFFA", $label) === 'KLVFFA');

$label = null;
ok('FASTA record + header captured',
   parse_sequence(">sp|P37840|SYUA_HUMAN alpha-synuclein\nKLVFF\nAGGVV\n", $label) === 'KLVFFAGGVV'
   && str_contains((string)$label, 'SYUA_HUMAN'));

$label = null;
ok('whitespace and case normalised', parse_sequence("  klv ffa \n", $label) === 'KLVFFA');

$label = null;
ok('BOM tolerated', parse_sequence("\xEF\xBB\xBFKLVFFA", $label) === 'KLVFFA');

$label = null;
ok('residue numbering and stop stripped', parse_sequence("1 KLVFFA 6*\n", $label) === 'KLVFFA');

// A gap must be REJECTED, not silently removed: dropping it would renumber
// every residue after it and shift every reported region.
throws('gapped sequence rejected', function () { $l = null; parse_sequence("KLV-FFA", $l); }, 'gap');
throws('non-standard residue rejected', function () { $l = null; parse_sequence("KLVFFX", $l); }, 'Unexpected character');
throws('multi-record FASTA rejected', function () { $l = null; parse_sequence(">a\nKLVFFA\n>b\nGGVVIA\n", $l); }, 'one sequence');
throws('empty input rejected', function () { $l = null; parse_sequence("   \n\n", $l); }, 'No sequence');
throws('over-length rejected', function () { $l = null; parse_sequence(str_repeat('A', MAX_LEN + 1), $l); }, 'limit');

echo "\nfetch_uniprot — accession validation (no network for the invalid cases)\n";
throws('entry name rejected with guidance', function () { fetch_uniprot('SYUA_HUMAN'); }, 'entry name');
throws('path traversal rejected',           function () { fetch_uniprot('../../etc/passwd'); }, 'not a valid');
throws('injection-ish input rejected',      function () { fetch_uniprot('P37840;curl evil'); }, 'not a valid');
throws('url rejected',                      function () { fetch_uniprot('https://evil.example/x'); }, 'not a valid');

echo "\njob_dir — id shape is checked before touching the filesystem\n";
ok('rejects traversal', job_dir('../../etc') === null);
ok('rejects short id',  job_dir('abc') === null);
ok('rejects non-hex',   job_dir(str_repeat('z', 32)) === null);

echo "\nrun_core — spawned with an argument array, JSON on stdin\n";
$d = run_core(['sequence' => 'KLVFFA', 'window' => 5]);
ok('returns all three tracks',
   isset($d['amyloid_core_score'], $d['amyloid_regions'], $d['v2_score'],
         $d['v2_regions'], $d['cham_profile'], $d['cham_regions']));
ok('per-residue arrays match sequence length',
   count($d['amyloid_core_score']) === 6 && count($d['v2_score']) === 6 && count($d['cham_profile']) === 6);
// AMY_THRESHOLD moved 0.3845 -> 0.4921 in the 2026-09-02 refit under the
// corrected chameleon scale,
// so L2 now crosses as well and the raw region is [[2,5]] rather than [[3,5]].
ok('KLVFFA amyloid core spans the LVFF core [[2,5]]',
   json_encode($d['amyloid_regions']) === '[[2,5]]', json_encode($d['amyloid_regions']));

// The core validates independently of the PHP layer: even if a bad sequence
// reached it, it refuses rather than scoring garbage.
throws('core rejects non-standard residue', function () { run_core(['sequence' => 'KLVFFX', 'window' => 5]); }, 'non-standard');
throws('core rejects bad window',           function () { run_core(['sequence' => 'KLVFFA', 'window' => 4]); }, 'window');

// A metacharacter-laden sequence must be rejected as INPUT, never executed.
throws('shell metacharacters rejected as input',
       function () { $l = null; parse_sequence('KLV$(id)FFA', $l); }, 'Unexpected character');

echo "\nminimum-region-length filter\n";
ok('window 3 floors at MIN_REGION_LEN (5)', min_region_len(3) === 5, (string)min_region_len(3));
ok('window 5 -> 5',                          min_region_len(5) === 5);
ok('window 7 demands the full window',       min_region_len(7) === 7, (string)min_region_len(7));

$sp = split_regions([[1, 5], [14, 14], [18, 18]], 5);
ok('single-residue runs dropped', json_encode($sp['kept']) === '[[1,5]]'
   && json_encode($sp['dropped']) === '[[14,14],[18,18]]', json_encode($sp));
$sp = split_regions([], 5);
ok('empty input is safe', $sp['kept'] === [] && $sp['dropped'] === []);
$sp = split_regions([[10, 14]], 5);
ok('run exactly at the minimum is KEPT (boundary)', json_encode($sp['kept']) === '[[10,14]]');
$sp = split_regions([[10, 13]], 5);
ok('run one short of the minimum is dropped', json_encode($sp['dropped']) === '[[10,13]]');

// End-to-end on a real sequence that produces BOTH a genuine segment and the
// isolated single-residue crossings this filter exists to remove.
$d = run_core(['sequence' => 'CLITWITRSKYVRWWVSYHV', 'window' => 5]);
ok('core still emits the raw unfiltered regions',
   json_encode($d['amyloid_regions']) === '[[1,5],[14,14]]', json_encode($d['amyloid_regions']));
$f = filtered_tracks($d);
ok('web layer keeps only the multi-residue segment',
   json_encode($f['amyloid']['kept']) === '[[1,5]]', json_encode($f['amyloid']['kept']));
ok('the artefact is retained as a short run, not deleted',
   count($f['amyloid']['dropped']) === 1);

$d2 = run_core(['sequence' => 'ITWCRMRFITWHLTVSYDEA', 'window' => 5]);
$f2 = filtered_tracks($d2);
// CHAM_THRESHOLD moved 0.4349 -> 0.1641 in the 2026-09-02 refit: the corrected
// chameleon scale has a much smaller positive range, so the cut-off had to come
// down with it and this 20-mer now yields one genuine multi-residue run plus one
// short artefact. It is 20 residues, i.e. above the peptide boundary, so the
// chameleon track is PROFILE-ONLY here and the web layer makes no calls from it
// at all -- filtered_tracks() still reports the raw split, which is what this
// checks.
ok('chameleon track: the raw split is still reported above the peptide boundary',
   json_encode($f2['cham']['kept']) === '[[8,15]]'
   && json_encode($f2['cham']['dropped']) === '[[1,3]]',
   json_encode($f2['cham']));
/* Above the peptide boundary the chameleon track reports RANKING instead of calls
   (benchmark/cham_track_audit.py: per-protein AUC 0.68 but no cut-off survives
   cross-validation at MCC > 0.08). These check the ranking is well formed -- best
   first, non-overlapping, inside the sequence -- not that any peak is correct. */
$pk = top_peaks($d2['cham_profile'], (int)$d2['window'], 5);
ok('ranked peaks are returned where the track is not thresholded', count($pk) > 0, json_encode($pk));
ok('ranked peaks are ordered best first',
   $pk === array_values(array_reverse(array_reverse($pk))) &&
   (function ($p) { for ($i = 1; $i < count($p); $i++) if ($p[$i][2] > $p[$i-1][2]) return false; return true; })($pk),
   json_encode($pk));
ok('ranked peaks do not overlap and stay inside the sequence',
   (function ($p, $n) {
       $seen = [];
       foreach ($p as $r) {
           if ($r[0] < 1 || $r[1] > $n || $r[0] > $r[1]) return false;
           for ($i = $r[0]; $i <= $r[1]; $i++) { if (isset($seen[$i])) return false; $seen[$i] = 1; }
       }
       return true;
   })($pk, (int)$d2['n']), json_encode($pk));
ok('the top ranked peak is the profile maximum',
   abs((float)$pk[0][2] - max(array_map('floatval', $d2['cham_profile']))) < 1e-9);
ok('a short profile still yields at most one peak per window',
   count(top_peaks(array_fill(0, 7, 0.5), 5, 5)) <= 4);

ok('chameleon is profile-only above the peptide boundary',
   track_profile_only('cham', $d2) !== null && track_unavailable('cham', $d2) === null);
ok('chameleon is thresholded below the peptide boundary',
   track_profile_only('cham', run_core(['sequence' => 'KLVFFA', 'window' => 5])) === null);
ok('the other tracks are never profile-only',
   track_profile_only('amyloid', $d2) === null && track_profile_only('v2', $d2) === null);

// The raw per-residue profile must never be touched by the filter.
ok('raw per-residue profile is unfiltered and full length',
   count($d['amyloid_core_score']) === 20 && $d['amyloid_core_score'][13] > (float)$d['amyloid_threshold'],
   'residue 14 should still be above threshold in the raw profile');

echo "\nresult_csv\n";
// Use a dedicated result rather than reusing $d: array + keeps the LEFT side's
// existing keys, so overriding n/sequence that way would silently do nothing.
$dcsv = run_core(['sequence' => 'KLVFFA', 'window' => 5]);
$csv  = result_csv($dcsv);
$lines = array_values(array_filter(explode("\n", $csv)));
// line 0 is the '#' filter note, line 1 the header, then one row per residue
ok('note + header + one row per residue', count($lines) === 8, 'got ' . count($lines));
ok('header names every track', str_contains($lines[1], 'amyloid_score')
   && str_contains($lines[1], 'v2_score') && str_contains($lines[1], 'cham_score'));
ok('CSV separates segment from short_run',
   str_contains($lines[1], 'amyloid_segment') && str_contains($lines[1], 'amyloid_short_run'));
ok('CSV carries a note about the filter', str_starts_with($lines[0], '#'));

echo "\nrun_evo_core — never throws, coverage-gated to cached benchmark sequences\n";
ok('TRACKS includes the evolutionary entry', isset(TRACKS['evolutionary']));

$evoUnknown = run_evo_core('MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALRPDEDRLSPLHSVYVDQWDWELVMGDGERLEPHTQ');
ok('unknown sequence -> unavailable, not an error', ($evoUnknown['available'] ?? true) === false);

// Pull one real sequence from the AmyPro benchmark set (the same file
// champ_evolutionary.py's cache was built from) so the "available" path is
// exercised against actual cached data, not a hand-typed sequence.
$amyproCsv = $root . '/benchmark/data/amypro_residues.csv';
if (is_file($amyproCsv) && ($fh = fopen($amyproCsv, 'r'))) {
    fgetcsv($fh, 0, ',', '"', ''); // header
    $row = fgetcsv($fh, 0, ',', '"', '');
    fclose($fh);
    $knownSeq = $row[0] ?? null;
    if ($knownSeq) {
        $evoKnown = run_evo_core($knownSeq);
        ok('known benchmark sequence -> available',
           ($evoKnown['available'] ?? false) === true, json_encode(array_slice($evoKnown, 0, 1)));
        if ($evoKnown['available'] ?? false) {
            ok('evolutionary profile length matches sequence',
               count($evoKnown['evolutionary_score']) === strlen($knownSeq));
            ok('evolutionary channels present',
               isset($evoKnown['channels']['cons'], $evoKnown['channels']['pssm_beta'], $evoKnown['channels']['pssm_qn']));
        }
    } else {
        echo "  (skipped: could not read a sequence from amypro_residues.csv)\n";
    }
} else {
    echo "  (skipped: benchmark/data/amypro_residues.csv not present in this checkout)\n";
}

echo "\nbackward compatibility — a result stored before this track existed\n";
// No evolutionary_* keys at all, exactly like a job on disk from before this
// feature shipped. filtered_tracks()/result_csv() must degrade gracefully
// (treat as unavailable), never warn or fatal on the missing keys.
$legacy = run_core(['sequence' => 'KLVFFA', 'window' => 5]);
unset($legacy['evolutionary_score'], $legacy['evolutionary_regions'], $legacy['evolutionary_threshold']);
$fl = filtered_tracks($legacy);
ok('legacy result: evolutionary track reads as empty, not a warning',
   $fl['evolutionary']['kept'] === [] && $fl['evolutionary']['dropped'] === []);
$csvLegacy = result_csv($legacy);
ok('legacy result: CSV still renders with the evolutionary columns blank',
   str_contains($csvLegacy, 'evolutionary_score') && strlen($csvLegacy) > 0);

echo "\ntrack_unavailable — the prion-aware track is domain-gated by length\n";
// The v2 combiner is fitted on full-length proteins and its dominant channel
// (Q/N) is anti-signal at peptide length, so below V2_MIN_LEN the track must be
// withheld rather than returned. See LEVEL5_FIXED_MODEL.md: fixed v2 scores
// AUC 0.513 on WaltzDB against 0.808 for the raw chameleon channel.
$pep  = run_core(['sequence' => 'KLVFFA', 'window' => 5]);                    // 6 aa
$prot = run_core(['sequence' => str_repeat('QQNGNQGQGG', 4), 'window' => 5]); // 40 aa
foreach ([$pep, $prot] as &$r) $r['evolutionary_available'] = false;
unset($r);

ok('peptide: v2 track is withheld', track_unavailable('v2', $pep) !== null);
ok('peptide: reason names the threshold and points at the amyloid track',
   str_contains(track_unavailable('v2', $pep)['why'], (string)V2_MIN_LEN) &&
   stripos(track_unavailable('v2', $pep)['explain'], 'amyloid-fibril-core') !== false);
ok('peptide: gate is "not applicable", distinct from the evolutionary "not available"',
   track_unavailable('v2', $pep)['head'] === 'Not applicable' &&
   track_unavailable('evolutionary', $pep)['head'] === 'Not available');
ok('peptide: the OTHER tracks stay readable',
   track_unavailable('amyloid', $pep) === null && track_unavailable('cham', $pep) === null);
ok('full-length protein: v2 track is readable', track_unavailable('v2', $prot) === null);
ok('the three shipped thresholds are the 2026-08-20 recalibrated values',
   abs((float)$d['amyloid_threshold'] - 0.4921) < 1e-9
   && abs((float)$d['v2_threshold'] - 0.7709) < 1e-9
   && abs((float)$d['cham_threshold'] - 0.1641) < 1e-9,
   $d['amyloid_threshold'] . '/' . $d['v2_threshold'] . '/' . $d['cham_threshold']);
ok('boundary: exactly V2_MIN_LEN residues is applicable',
   track_unavailable('v2', ['n' => V2_MIN_LEN]) === null &&
   track_unavailable('v2', ['n' => V2_MIN_LEN - 1]) !== null);

// The gate lives in the web layer only: it must hide nothing from the core's
// own output, exactly like the short-run filter.
ok('gate hides nothing: raw v2 profile and score survive for a peptide',
   count($pep['v2_score']) === 6 && isset($pep['peptide_v2_score']));
ok('gate hides nothing: CSV still carries the raw v2 column for a peptide',
   str_contains(result_csv($pep), 'v2_score'));
// A stored job from before the gate existed has no 'n' mismatch to worry about,
// but a malformed one might lack 'n' entirely — must not fatal.
ok('missing n does not fatal', track_unavailable('v2', []) !== null);

echo "\npeptide_mode — short inputs are scored as one peptide, not searched for segments\n";
// At n=6, window 5, the segment floor is 5: a "segment" would have to span 83%
// of the input, so KLVFFA's 3-residue VFF core could never be called however
// strong it is. A peptide is the unit of prediction, not a sequence to localise
// within -- which is also how the amyloid-core combiner was fitted (WaltzDB
// entries carry whole-peptide labels).
$hex   = run_core(['sequence' => 'KLVFFA', 'window' => 5]);                       // 6 aa
$mid   = run_core(['sequence' => 'KLVFFAEDVGSNK', 'window' => 5]);                // 13 aa
$long  = run_core(['sequence' => 'GSNKGAIIGLMVGGVVIA', 'window' => 5]);           // 18 aa
foreach ([$hex, $mid, $long] as &$r) $r['evolutionary_available'] = false;
unset($r);

ok('hexapeptide is in peptide mode', peptide_mode($hex));
ok('13-mer is still a peptide', peptide_mode($mid));
ok('18-mer is scored by segments', !peptide_mode($long));
ok('boundary matches the peptide/protein boundary the v2 gate uses',
   peptide_mode(['n' => V2_MIN_LEN - 1, 'window' => 5]) &&
   !peptide_mode(['n' => V2_MIN_LEN, 'window' => 5]));
// The guard exists so a larger floor or window can never leave a sequence in
// segment mode where a conforming segment would span most of it.
ok('guard: a floor larger than the boundary widens peptide mode',
   peptide_mode(['n' => V2_MIN_LEN + 2, 'window' => 7]) === (V2_MIN_LEN + 2 < max(V2_MIN_LEN, 14)));

// KLVFFA is the case that motivated this: the model calls it amyloidogenic, and
// before peptide mode the UI reported "0 segments" for it.
$ps = peptide_score('amyloid', $hex);
ok('KLVFFA reads as amyloidogenic at the peptide level',
   $ps !== null && $ps > (float)$hex['amyloid_threshold'], '(score ' . $ps . ')');
ok('peptide score equals the core\'s own peptide_*_score',
   abs($ps - (float)$hex['peptide_amyloid_score']) < 1e-9);
ok('a track with no peptide_*_score falls back to the profile maximum',
   abs(peptide_score('cham', $hex) - max($hex['cham_profile'])) < 1e-9);
ok('peptide mode hides nothing: raw regions survive',
   $hex['amyloid_regions'] === [[2, 5]], '(LVFF core still in the core output)');


/* ------------------------------------------------------------ construct panel
   A multi-record FASTA is a panel of constructs of one protein, compared against
   the first record. These exercise the parser, the comparison core and the two
   distinctions the report is built on: score changes are local while call
   changes need not be, and a segment that falls outside a construct's extent is
   not the same as one it lost. */
echo "\nsplit_fasta / parse_records\n";

ok('plain text is one record', count(split_fasta("KLVFFA")) === 1);
ok('two records are two records', count(split_fasta(">a\nKLVFFA\n>b\nGGVVIA\n")) === 2);
ok('blank lines and wrapping do not create records',
   count(split_fasta(">a\nKLV\n\nFFA\n\n>b\nGGVVIA\n")) === 2);

$p = parse_records(">wt\nKLVFFAEDVGSNKGAIIGLMV\n>m1\nKLVFFAEDVGSNKGAIIGLMP\n");
ok('parse_records keeps both records', count($p['records']) === 2 && !$p['skipped']);
ok('parse_records labels from the header', $p['records'][0]['label'] === 'wt');

// One unusable record must not fail the panel: it is set aside with a reason.
$p = parse_records(">wt\nKLVFFAEDVGSNKGAIIGLMV\n>bad\nKLVFFX\n>ok\nKLVFFAEDVGSNKGAIIGLMP\n");
ok('a bad record is skipped, not fatal', count($p['records']) === 2 && count($p['skipped']) === 1);
ok('the skip reason names the record', str_contains($p['skipped'][0]['reason'], 'record 2'));

// The first record is the reference, so there is no panel without it.
throws('an unusable reference IS fatal',
       fn() => parse_records(">bad\nKLVFFX\n>ok\nKLVFFA\n"), 'first record');

$long = str_repeat('KLVFFAEDVG', PANEL_MAX_WT_LEN / 10 + 1);
throws('an over-long reference is refused with the panel limit, not the single one',
       fn() => parse_records(">wt\n$long\n>m\n$long\n"), 'construct panel');

echo "\nchamp_panel core\n";

$wt   = 'MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA';
$a30p = substr($wt, 0, 29) . 'P' . substr($wt, 30);
$patch = substr($wt, 0, 45) . 'VVI' . substr($wt, 48);   // E46V G47V V48I
$trunc = substr($wt, 0, 95);
$ins   = substr($wt, 0, 60) . 'QQQQQQQQQQQQ' . substr($wt, 60);

$req = [
    'records' => [
        ['name' => 'WT',    'seq' => $wt],
        ['name' => 'A30P',  'seq' => $a30p],
        ['name' => 'patch', 'seq' => $patch],
        ['name' => 'trunc', 'seq' => $trunc],
        ['name' => 'ins',   'seq' => $ins],
        ['name' => 'same',  'seq' => $wt],
    ],
    'window' => 5, 'min_region_len' => min_region_len(5), 'v2_min_len' => V2_MIN_LEN,
    'epsilon' => PANEL_EPSILON, 'min_identity' => PANEL_MIN_IDENTITY, 'peptide_mode' => false,
    'track_policy' => ['amyloid' => 'calls', 'v2' => 'calls', 'cham' => 'profile_only'],
];
$pan = run_panel_core($req);
$by = [];
foreach ($pan['variants'] as $v) $by[$v['name']] = $v;

ok('every construct comes back', count($pan['variants']) === 5);
ok('the reference is not one of them', !isset($by['WT']));
ok('an identical copy reports no differences',
   $by['same']['identical'] === true && $by['same']['diff_label'] === 'identical to WT');
ok('an identical copy moves nothing on any track',
   $by['same']['tracks']['amyloid']['verdict'] === 'unchanged'
   && $by['same']['tracks']['v2']['max_abs_delta'] == 0);

ok('a substitution is named in reference numbering', $by['A30P']['diff_label'] === 'A30P');

/* The claim the whole report rests on: a substitution can only move the profile
   inside its own smoothing window. If this ever fails, the difference map is
   showing something that is not there. */
$half = intdiv(5, 2);
$far = 0;
foreach ($by['A30P']['tracks']['amyloid']['delta']['pos'] as $pos) {
    if (abs($pos - 30) > $half) $far++;
}
ok('a substitution moves the profile only inside its own window', $far === 0,
   "($far positions outside 30 +/- $half)");

ok('a hydrophobic patch gains an amyloid segment',
   $by['patch']['tracks']['amyloid']['verdict'] === 'gained'
   && count($by['patch']['tracks']['amyloid']['gained']) === 1);
ok('a gained segment carries both coordinate systems',
   isset($by['patch']['tracks']['amyloid']['gained'][0]['wt'],
         $by['patch']['tracks']['amyloid']['gained'][0]['var']));

/* A C-terminal truncation: identity over the shared residues is perfect, the
   missing tail is reported as coverage, and reference segments beyond the end
   are outside the construct rather than lost by it. */
ok('a truncation stays 100% identical over what it covers', $by['trunc']['identity'] == 1.0);
ok('a truncation reports the missing tail as coverage', $by['trunc']['coverage'] < 0.7);
ok('the missing tail is listed as deleted positions',
   $by['trunc']['deleted'] === [[96, 140]]);
ok('a truncation is not called a substitution panel', $by['trunc']['n_sub'] === 0);
ok('nothing beyond the construct is called lost',
   $by['trunc']['tracks']['amyloid']['lost'] === []);

ok('an insertion is named by length and junction',
   $by['ins']['n_ins'] === 12 && str_contains($by['ins']['diff_label'], 'after 60'));
ok('an insertion does not shift the numbering of what follows',
   $by['ins']['n_sub'] === 0 && $by['ins']['n_del'] === 0);

/* Alignment routing: equal-length records never reach the aligner, indels are
   resolved by trimming, and neither needs EMBOSS. */
ok('equal-length constructs are compared without an aligner',
   $pan['aligner']['stats']['positional'] === 3, '(A30P, patch, same)');
ok('indels are resolved by trimming, not by EMBOSS',
   $pan['aligner']['stats']['trivial'] === 2 && $pan['aligner']['stats']['needle'] === 0);

/* A record that is not a construct of the reference is reported, not compared,
   and never silently scored against coordinates it does not share. */
$req2 = $req;
$req2['records'] = [
    ['name' => 'WT', 'seq' => $wt],
    ['name' => 'unrelated', 'seq' => 'MKTIIALSYIFCLVFADYKDDDDKGGSHHHHHHWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKM'],
];
$pan2 = run_panel_core($req2);
ok('an unrelated record is not compared', $pan2['variants'][0]['comparable'] === false);
ok('and says why', str_contains($pan2['variants'][0]['reason'], 'identical'));

/* Peptide panels: below the peptide boundary there are no segments to gain or
   lose, so the comparison is on the whole-peptide score. The overlap floor has
   to follow the reference length or every hexapeptide record would be refused. */
$req3 = [
    'records' => [['name' => 'KLVFFA', 'seq' => 'KLVFFA'],
                  ['name' => 'KLPFFA', 'seq' => 'KLPFFA']],
    'window' => 5, 'min_region_len' => min_region_len(5), 'v2_min_len' => V2_MIN_LEN,
    'epsilon' => PANEL_EPSILON, 'min_identity' => PANEL_MIN_IDENTITY, 'peptide_mode' => true,
    'track_policy' => ['amyloid' => 'calls', 'v2' => 'unavailable', 'cham' => 'calls'],
];
$pan3 = run_panel_core($req3);
$v3 = $pan3['variants'][0];
ok('a hexapeptide construct is comparable', $v3['comparable'] === true);
ok('a proline in the core drops it below the amyloid threshold',
   $v3['tracks']['amyloid']['verdict'] === 'crossed');
ok('peptide mode compares whole-peptide scores, not segments',
   isset($v3['tracks']['amyloid']['peptide_delta'])
   && $v3['tracks']['amyloid']['peptide_delta'] < 0);
ok('a track outside its length domain stays unavailable in a panel',
   $pan3['variants'][0]['tracks']['v2']['verdict'] === 'unavailable');

echo "\npanel downloads\n";
$fake = ['wt' => $pan['wt'], 'variants' => $pan['variants'], 'window' => 5,
         'min_region_len' => 5, 'epsilon' => PANEL_EPSILON, 'peptide_mode' => false];
$csv = panel_summary_csv($fake);
$lines = explode("\n", trim($csv));
ok('summary CSV has a header, the reference and every construct',
   count($lines) === 2 + count($pan['variants']));
ok('summary CSV names the reference row as such', str_contains($lines[1], ',reference,'));
ok('summary CSV quotes a field containing a comma',
   substr_count($lines[0], ',') === substr_count($lines[2], ','),
   '(column counts must match)');

ob_start();
panel_delta_matrix($fake, 'amyloid');
$mat = ob_get_clean();
$rows = explode("\n", trim($mat));
ok('difference matrix has one row per reference residue', count($rows) === 1 + (int)$pan['wt']['n']);
/* An empty cell is "this construct has no such residue", a zero is "the score is
   identical". Conflating the two would turn a deletion into a claim of no change. */
$truncCol = array_search('trunc', explode(',', $rows[0]), true);
$row100 = explode(',', $rows[100]);
ok('a deleted residue is an empty cell, not a zero', $truncCol !== false && $row100[$truncCol] === '');
$row30 = explode(',', $rows[30]);
ok('an unchanged residue is a zero', $row30[$truncCol] === '0');


/* ------------------------------------------------------------------ limits
   The record and residue caps live in TWO places: PANEL_MAX_* here in the web
   layer, and MAX_* in champ_panel.py. The core enforces whatever the request
   asks for and falls back to its own constants only when driven directly, so
   the failure this section guards against is the two drifting apart and the
   LOWER one silently deciding the real limit. That is exactly what happened
   when the cap was 1000: raising it here alone changed the error message and
   nothing else. */
echo "\npanel limits\n";

ok('the record cap is the one the page advertises', PANEL_MAX_RECORDS === 10000);
ok('the residue cap is sized for full-length constructs at that record count',
   PANEL_MAX_TOTAL === 5000000,
   '(500 aa x PANEL_MAX_RECORDS; raising records alone only buys shorter ones)');
/* Alignment cost is the PRODUCT of the two lengths, so this one deliberately
   did NOT rise with the record count. */
ok('the reference cap did not rise with the record count', PANEL_MAX_WT_LEN === 2000);

$overRec = ">wt\nKLVFFAEDVG\n" . str_repeat(">c\nKLVFFAEDVG\n", PANEL_MAX_RECORDS + 1);
throws('a panel over the record cap is refused, by this layer',
       fn() => parse_records($overRec), 'limited to');

/* The core must honour the limits the web layer sends rather than its own, or
   the two constants drift and the smaller one wins without saying so. */
$tiny = ['records' => [['name' => 'wt', 'seq' => $wt], ['name' => 'c', 'seq' => $a30p],
                       ['name' => 'c2', 'seq' => $patch]],
         'window' => 5, 'min_region_len' => min_region_len(5), 'v2_min_len' => V2_MIN_LEN,
         'epsilon' => PANEL_EPSILON, 'min_identity' => PANEL_MIN_IDENTITY,
         'peptide_mode' => false,
         'track_policy' => ['amyloid' => 'calls', 'v2' => 'calls', 'cham' => 'profile_only'],
         'max_records' => 2];
$caught = '';
try { run_panel_core($tiny); } catch (Throwable $e) { $caught = $e->getMessage(); }
ok('the core enforces the record cap the request sends, not its own',
   $caught !== '', '(a 3-record panel under max_records=2 must fail)');

$tiny2 = $tiny; unset($tiny2['max_records']); $tiny2['max_total'] = 10;
$caught2 = '';
try { run_panel_core($tiny2); } catch (Throwable $e) { $caught2 = $e->getMessage(); }
ok('the core enforces the residue cap the request sends', $caught2 !== '');

$tiny3 = $tiny; unset($tiny3['max_records']); $tiny3['max_wt_len'] = 10;
$caught3 = '';
try { run_panel_core($tiny3); } catch (Throwable $e) { $caught3 = $e->getMessage(); }
ok('the core enforces the reference cap the request sends', $caught3 !== '');

/* The upload ceiling has to clear what the record cap allows through, or the
   caps below it are unreachable and a legitimate panel is refused by size. */
ok('the upload cap clears a full-size panel',
   MAX_UPLOAD > PANEL_MAX_RECORDS * 520,
   '(10000 records x ~500 aa plus FASTA headers)');

/* Nested deliberately: needle < core kill < nginx. If the core's kill were the
   smallest the user would get a truncated child instead of an error. */
ok('the core timeout leaves room for the aligner beneath it', PANEL_CORE_TIMEOUT > 480);

printf("\n%d passed, %d failed\n", $pass, $fail);
exit($fail === 0 ? 0 : 1);
