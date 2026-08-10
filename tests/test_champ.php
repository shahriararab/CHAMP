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
         $d['v2_regions'], $d['beta_profile'], $d['beta_regions']));
ok('per-residue arrays match sequence length',
   count($d['amyloid_core_score']) === 6 && count($d['v2_score']) === 6 && count($d['beta_profile']) === 6);
ok('KLVFFA amyloid core is the VFF segment [[3,5]]',
   json_encode($d['amyloid_regions']) === '[[3,5]]', json_encode($d['amyloid_regions']));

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
   json_encode($d['amyloid_regions']) === '[[1,5],[14,14],[18,18]]', json_encode($d['amyloid_regions']));
$f = filtered_tracks($d);
ok('web layer keeps only the multi-residue segment',
   json_encode($f['amyloid']['kept']) === '[[1,5]]', json_encode($f['amyloid']['kept']));
ok('the two artefacts are retained as short runs, not deleted',
   count($f['amyloid']['dropped']) === 2);

$d2 = run_core(['sequence' => 'ITWCRMRFITWHLTVSYDEA', 'window' => 5]);
$f2 = filtered_tracks($d2);
ok('beta track: 3-residue run filtered, 8-residue segment kept',
   json_encode($f2['beta']['kept']) === '[[8,15]]' && json_encode($f2['beta']['dropped']) === '[[1,3]]',
   json_encode($f2['beta']));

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
   && str_contains($lines[1], 'v2_score') && str_contains($lines[1], 'beta_score'));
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

printf("\n%d passed, %d failed\n", $pass, $fail);
exit($fail === 0 ? 0 : 1);
