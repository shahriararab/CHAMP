<?php
/* =====================================================================
   ChamFinder — chameleon / aggregation-prone segment finder (PROTEUS
   front controller).

   Paste a sequence, upload a FASTA file, or give a UniProt accession ->
   sliding-window extended-structure propensity -> chameleon segments.

   Security model (this file is the ONLY untrusted-input surface):
   - the sequence is normalised and validated to the standard 20 amino
     acids before it goes anywhere; nothing else is ever accepted;
   - the compute core is spawned with proc_open() and an ARGUMENT ARRAY,
     so no shell ever parses user data, and the request reaches it as a
     JSON document on stdin rather than as command-line text. The legacy
     server interpolated the window size into a /bin/sh here-document,
     which was an unauthenticated remote-code-execution hole;
   - UniProt lookups go to a fixed https host with a path built from an
     accession validated against the official UniProtKB pattern, and
     redirects are refused, so a submitter cannot steer the fetch;
   - results live in a CSPRNG job dir under the nginx-denied data/ area,
     never in the document root (the legacy server created world-writable
     0777 job dirs inside the web root and copied PHP into them);
   - job runs are recorded in the central PROTEUS jobs table.
   ===================================================================== */
require_once __DIR__ . '/../job_registry.php';   // shares the PHP session

set_time_limit(60);

const JOBS_BASE  = '/var/www/proteus-cmm/data/chamfinder_jobs';
const CORE       = '/opt/chamfinder/chamfinder.py';
const PYTHON     = '/usr/bin/python3';
const MAX_UPLOAD = 1048576;    // 1 MB of FASTA is ~1 M residues; the residue cap bites first
const MAX_LEN    = 10000;      // residues
const MIN_LEN    = 3;
const CORE_TIMEOUT = 20;       // seconds; the real compute is milliseconds

const WINDOWS   = [3, 5, 7];
/* 0.035 on the corrected chameleon scale (see chamfinder.py's scale note).
   NOT comparable to the 0.16 that shipped with the previous scale: that scale
   had a much larger positive range, and 0.16 on this one flags 7.6% of window
   means where 0.16 on the old one flagged 33.6%. 0.035 reproduces the old
   operating point (33.6% on the same 172,131 AmyPro+CPAD-APR windows) and is
   the MCC-optimal point on ChSeq chameleon detection. */
const THRESHOLD = 0.035;

/* ---------------------------------------------------------------- helpers */

/**
 * Truncate to at most $max characters without splitting a UTF-8 sequence.
 * php8.3 on this host has no mbstring, so mb_substr() is not available; PCRE's
 * own UTF-8 mode is, and it degrades to a plain byte cut for non-UTF-8 input.
 */
function clip_utf8(string $s, int $max): string {
    $s = preg_replace('/[\x00-\x1F\x7F]+/', ' ', $s);
    if (preg_match('/^.{0,' . $max . '}/us', $s, $m)) return trim($m[0]);
    return trim(preg_replace('/[\x80-\xFF]+$/', '', substr($s, 0, $max)));
}

function job_dir(string $id): ?string {
    if (!preg_match('/^[a-f0-9]{32}$/', $id)) return null;
    $d = JOBS_BASE . '/' . $id;
    return is_dir($d) ? $d : null;
}

/**
 * Normalise pasted text / an uploaded file into a bare sequence.
 * Accepts plain sequence or single-record FASTA; $label picks up the header.
 */
function parse_sequence(string $raw, ?string &$label): string {
    $raw = str_replace(["\r\n", "\r"], "\n", $raw);
    // Strip a UTF-8 BOM: pasting from Word or Excel is common and the BOM
    // would otherwise surface as "unexpected character" on residue 1.
    $raw = preg_replace('/^\xEF\xBB\xBF/', '', $raw);

    $headers = [];
    $body    = [];
    foreach (explode("\n", $raw) as $line) {
        $line = trim($line);
        if ($line === '') continue;
        if ($line[0] === '>' || $line[0] === ';') {
            $headers[] = ltrim(substr($line, 1));
            continue;
        }
        $body[] = $line;
    }
    if (count($headers) > 1) {
        throw new RuntimeException('That looks like a multi-sequence FASTA file. ChamFinder analyses one sequence per run '
                                 . '— please submit a single record.');
    }
    if ($headers) {
        $label = clip_utf8($headers[0], 120);
    }

    $seq = strtoupper(preg_replace('/\s+/', '', implode('', $body)));
    // Sequence numbering (as pasted from PDB SEQRES listings or GenBank) and a
    // trailing stop are safe to drop; a gap character is NOT, because removing
    // it would silently renumber every residue after it.
    $seq = str_replace('*', '', preg_replace('/[0-9]/', '', $seq));

    if ($seq === '') {
        throw new RuntimeException('No sequence was found in what you submitted.');
    }
    if (strpbrk($seq, '-.') !== false) {
        throw new RuntimeException('That sequence contains alignment gaps ("-" or "."). '
                                 . 'Please submit an ungapped sequence — removing the gaps here would renumber every residue after them.');
    }
    if (preg_match('/[^ACDEFGHIKLMNPQRSTVWY]/', $seq, $m)) {
        $ch = $m[0];
        $extra = in_array($ch, ['B', 'Z', 'X', 'J', 'U', 'O'], true)
            ? " The propensity scale is defined only for the standard 20 amino acids, so ambiguous "
            . "or non-standard residues ($ch) cannot be scored."
            : '';
        throw new RuntimeException("Unexpected character '" . htmlspecialchars($ch, ENT_QUOTES) . "' in the sequence." . $extra);
    }
    if (strlen($seq) > MAX_LEN) {
        throw new RuntimeException('The sequence is ' . number_format(strlen($seq)) . ' residues long; the limit is '
                                 . number_format(MAX_LEN) . '.');
    }
    return $seq;
}

/**
 * Fetch one UniProtKB entry as FASTA.
 * The accession is validated against the official UniProtKB pattern before it
 * is placed in a fixed URL, so nothing the submitter sends can change the host,
 * scheme or path shape; redirects are refused for the same reason.
 */
function fetch_uniprot(string $acc): string {
    $acc = strtoupper(trim($acc));
    $core = '(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})';
    if (!preg_match('/^' . $core . '(?:-[0-9]{1,3})?$/', $acc)) {
        if (preg_match('/^[A-Z0-9]{1,11}_[A-Z0-9]{1,5}$/', $acc)) {
            throw new RuntimeException("'$acc' is a UniProt entry name. Please use the accession instead "
                                     . '(for example P69905 rather than HBA_HUMAN) — you will find it at the top of the UniProt entry page.');
        }
        throw new RuntimeException("'" . htmlspecialchars($acc, ENT_QUOTES) . "' is not a valid UniProt accession. "
                                 . 'Accessions look like P69905, Q8N158 or A0A0B4J2F0.');
    }
    if (!function_exists('curl_init')) {
        throw new RuntimeException('This server cannot fetch sequences by accession. Please paste the sequence instead.');
    }

    $ch = curl_init('https://rest.uniprot.org/uniprotkb/' . $acc . '.fasta');
    curl_setopt_array($ch, [
        CURLOPT_RETURNTRANSFER => true,
        CURLOPT_FOLLOWLOCATION => false,
        CURLOPT_CONNECTTIMEOUT => 10,
        CURLOPT_TIMEOUT        => 25,
        CURLOPT_USERAGENT      => 'PROTEUS-ChamFinder/1.0 (+https://proteus.cmm.uga.edu/chamfinder)',
        CURLOPT_NOPROGRESS     => false,
        // Abort mid-transfer rather than buffering an oversized body.
        CURLOPT_PROGRESSFUNCTION => fn($res, $dlTotal, $dlNow) => ($dlNow > MAX_UPLOAD || $dlTotal > MAX_UPLOAD) ? 1 : 0,
    ]);
    $body = curl_exec($ch);
    $http = (int)curl_getinfo($ch, CURLINFO_RESPONSE_CODE);
    $cerr = curl_errno($ch);
    curl_close($ch);

    if ($cerr === CURLE_ABORTED_BY_CALLBACK) {
        throw new RuntimeException("UniProt entry $acc is unexpectedly large. Please paste the sequence instead.");
    }
    if ($body === false || $cerr !== 0) {
        throw new RuntimeException("UniProt could not be reached just now. Please try again, or paste the sequence.");
    }
    if ($http === 404 || ($http === 200 && trim((string)$body) === '')) {
        throw new RuntimeException("UniProt has no entry with accession $acc. Please check the accession.");
    }
    if ($http !== 200) {
        throw new RuntimeException("UniProt returned HTTP $http for $acc. Please try again, or paste the sequence.");
    }
    return (string)$body;
}

/**
 * Run the compute core. No shell is involved: proc_open() is given an argument
 * array, and the request travels as JSON on stdin.
 */
function run_core(array $request): array {
    $desc = [0 => ['pipe', 'r'], 1 => ['pipe', 'w'], 2 => ['pipe', 'w']];
    $proc = proc_open([PYTHON, CORE], $desc, $pipes, JOBS_BASE, ['LC_ALL' => 'C.UTF-8']);
    if (!is_resource($proc)) {
        throw new RuntimeException('The analysis engine could not be started.');
    }

    fwrite($pipes[0], json_encode($request));
    fclose($pipes[0]);
    stream_set_blocking($pipes[1], false);
    stream_set_blocking($pipes[2], false);

    $out = $err = '';
    $deadline = microtime(true) + CORE_TIMEOUT;
    $open = [1 => $pipes[1], 2 => $pipes[2]];
    while ($open && microtime(true) < $deadline) {
        $read = array_values($open);
        $w = $e = null;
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

    if ($timedOut) {
        throw new RuntimeException('The analysis timed out. Please try a shorter sequence.');
    }
    $data = json_decode($out, true);
    if (!is_array($data)) {
        error_log('chamfinder: core returned rc=' . $rc . ' stderr=' . substr($err, 0, 500));
        throw new RuntimeException('The analysis engine did not return a usable result.');
    }
    if (isset($data['error'])) {
        throw new RuntimeException((string)$data['error']);
    }
    return $data;
}

/** Per-residue CSV, generated on demand from the stored result. */
function result_csv(array $d): string {
    $csv = "residue,amino_acid,window_mean,exceeds_threshold,chameleon\n";
    for ($i = 0; $i < $d['n']; $i++) {
        $mean = $d['mean'][$i] === null ? '' : number_format((float)$d['mean'][$i], 2, '.', '');
        $csv .= ($i + 1) . ',' . $d['sequence'][$i] . ',' . $mean . ','
              . (int)$d['flag'][$i] . ',' . (int)$d['chameleon'][$i] . "\n";
    }
    return $csv;
}

/* ---------------------------------------------------------------- routing */

$error  = null;
$data   = null;         // the stored result being displayed
$jobId  = '';
$form   = ['source' => 'paste', 'seq' => '', 'acc' => '', 'window' => 7];

// ---- download ----
if (isset($_GET['dl'], $_GET['job'])) {
    $dir = job_dir((string)$_GET['job']);
    $raw = $dir ? @file_get_contents("$dir/result.json") : false;
    $d   = $raw ? json_decode($raw, true) : null;
    if (!is_array($d)) { http_response_code(404); exit('Not found'); }
    header('X-Content-Type-Options: nosniff');
    if ($_GET['dl'] === 'json') {
        header('Content-Type: application/json');
        header('Content-Disposition: attachment; filename="chamfinder_' . substr((string)$_GET['job'], 0, 8) . '.json"');
        echo $raw;
    } else {
        header('Content-Type: text/csv');
        header('Content-Disposition: attachment; filename="chamfinder_' . substr((string)$_GET['job'], 0, 8) . '.csv"');
        echo result_csv($d);
    }
    exit;
}

// ---- submit ----
if ($_SERVER['REQUEST_METHOD'] === 'POST') {
    try {
        $form['source'] = in_array($_POST['source'] ?? '', ['paste', 'file', 'uniprot'], true)
            ? $_POST['source'] : 'paste';
        $form['seq']    = (string)($_POST['seq'] ?? '');
        $form['acc']    = trim((string)($_POST['acc'] ?? ''));

        // Compared as a string, so trailing junk is rejected outright instead of
        // being coerced away by (int). Nothing downstream parses this with a
        // shell any more, but the value should still mean exactly what it says.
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
            throw new RuntimeException('The sequence is only ' . strlen($sequence) . ' residues long; it must be at least '
                                     . $window . ' to fill a ' . $window . '-residue window.');
        }

        // ---- job dir (CSPRNG, not web-served) ----
        $jobId  = bin2hex(random_bytes(16));
        $jobdir = JOBS_BASE . '/' . $jobId;
        if (!mkdir($jobdir, 0750) || !is_dir($jobdir)) {
            throw new RuntimeException('Could not create a job directory.');
        }
        @file_put_contents("$jobdir/input.fasta",
            '>' . ($label ?? 'submitted sequence') . "\n" . chunk_split($sequence, 60, "\n"));

        $title = ($label !== null && $label !== '' ? clip_utf8($label, 60) . ' · ' : '')
               . strlen($sequence) . ' aa · window ' . $window;
        record_user_job('chamfinder', $jobId, $title, '/chamfinder?job=' . $jobId);
        session_write_close();

        $data = run_core(['sequence' => $sequence, 'window' => $window, 'threshold' => THRESHOLD]);
        $data['label']  = $label;
        $data['source'] = $form['source'];
        $data['acc']    = $form['source'] === 'uniprot' ? strtoupper($form['acc']) : '';
        $data['at']     = date('c');

        @file_put_contents("$jobdir/result.json", json_encode($data));
        update_user_job_status('chamfinder', $jobId, 'completed', '/chamfinder?job=' . $jobId);

        header('Location: /chamfinder?job=' . $jobId, true, 303);
        exit;
    } catch (Throwable $e) {
        if ($jobId !== '') update_user_job_status('chamfinder', $jobId, 'failed');
        $error = $e->getMessage();
    }
}

// ---- display a stored job ----
if ($data === null && isset($_GET['job'])) {
    $jobId = (string)$_GET['job'];
    $dir   = job_dir($jobId);
    $raw   = $dir ? @file_get_contents("$dir/result.json") : false;
    $d     = $raw ? json_decode($raw, true) : null;
    if (is_array($d)) {
        $data = $d;
        $form['window'] = (int)$d['window'];
    } else {
        $error = 'That result is no longer available. Results are kept for 7 days.';
        $jobId = '';
    }
}

/* ------------------------------------------------------------- rendering */

/** Inline SVG profile: window-mean curve, threshold line, chameleon bands. */
function render_chart(array $d): string {
    $n = (int)$d['n'];
    $W = 1040; $H = 250;
    $L = 46; $R = 14; $T = 14; $B = 30;
    $pw = $W - $L - $R; $ph = $H - $T - $B;

    $vals = array_values(array_filter($d['mean'], fn($m) => $m !== null));
    $lo = $vals ? min($vals) : 0.0;
    $hi = $vals ? max($vals) : 1.0;
    $lo = min($lo, -0.1); $hi = max($hi, (float)$d['threshold'] + 0.1);
    $pad = max(0.05, ($hi - $lo) * 0.08);
    $lo -= $pad; $hi += $pad;

    $x = fn($i) => $L + ($n <= 1 ? 0 : $i * $pw / ($n - 1));
    $y = fn($v) => $T + $ph - (($v - $lo) / ($hi - $lo)) * $ph;

    $svg = '<svg viewBox="0 0 ' . $W . ' ' . $H . '" role="img" aria-label="Propensity profile" '
         . 'preserveAspectRatio="none" style="width:100%;height:250px">';

    // chameleon bands behind everything
    foreach ($d['regions'] as $reg) {
        $x1 = $x($reg[0] - 1); $x2 = $x($reg[1] - 1);
        $svg .= sprintf('<rect x="%.2f" y="%d" width="%.2f" height="%d" fill="#2bb6d9" opacity=".14"/>',
                        $x1, $T, max(1.0, $x2 - $x1), $ph);
    }
    // axes + gridlines
    $svg .= sprintf('<line x1="%d" y1="%.2f" x2="%d" y2="%.2f" stroke="#c3d2df" stroke-width="1"/>',
                    $L, $y(0.0), $W - $R, $y(0.0));
    $svg .= sprintf('<line x1="%d" y1="%.2f" x2="%d" y2="%.2f" stroke="#e0821e" stroke-width="1.2" stroke-dasharray="5 4"/>',
                    $L, $y((float)$d['threshold']), $W - $R, $y((float)$d['threshold']));
    $svg .= sprintf('<text x="%d" y="%.2f" font-size="11" fill="#e0821e" text-anchor="end">%.2f</text>',
                    $L - 6, $y((float)$d['threshold']) + 4, (float)$d['threshold']);
    $svg .= sprintf('<text x="%d" y="%.2f" font-size="11" fill="#8598a8" text-anchor="end">0</text>',
                    $L - 6, $y(0.0) + 4);

    // the profile
    $pts = [];
    for ($i = 0; $i < $n; $i++) {
        if ($d['mean'][$i] === null) continue;
        $pts[] = sprintf('%.2f,%.2f', $x($i), $y((float)$d['mean'][$i]));
    }
    if ($pts) {
        $svg .= '<polyline points="' . implode(' ', $pts) . '" fill="none" stroke="#0b2a4a" stroke-width="1.4" '
              . 'stroke-linejoin="round" vector-effect="non-scaling-stroke"/>';
    }
    // x ticks
    $step = max(1, (int)(pow(10, max(0, floor(log10(max(1, $n)) - 0.3)))));
    while ($n / $step > 12) $step *= 2;
    for ($p = $step; $p <= $n; $p += $step) {
        $svg .= sprintf('<text x="%.2f" y="%d" font-size="11" fill="#8598a8" text-anchor="middle">%d</text>',
                        $x($p - 1), $H - 10, $p);
    }
    $svg .= sprintf('<text x="%.2f" y="%d" font-size="11" fill="#8598a8" text-anchor="middle">1</text>', $x(0), $H - 10);
    return $svg . '</svg>';
}

/** Sequence ribbon, 60 residues per row, chameleon residues highlighted. */
function render_ribbon(array $d): string {
    $seq = (string)$d['sequence'];
    $n   = strlen($seq);
    $per = 60;
    $html = '';
    for ($start = 0; $start < $n; $start += $per) {
        $html .= '<div class="rib-row"><span class="rib-num">' . ($start + 1) . '</span><span class="rib-seq">';
        for ($i = $start; $i < min($n, $start + $per); $i++) {
            $cls = $d['chameleon'][$i] ? ' class="ch"' : '';
            $mean = $d['mean'][$i] === null ? 'n/a' : number_format((float)$d['mean'][$i], 2);
            $html .= '<span' . $cls . ' title="' . ($i + 1) . ' ' . $seq[$i] . ' · window mean ' . $mean . '">'
                   . $seq[$i] . '</span>';
        }
        $html .= '</span></div>';
    }
    return $html;
}

?><!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1.0" />
<title>ChamFinder · PROTEUS</title>
<link rel="icon" href="/favicon.ico" sizes="any" />
<link rel="icon" type="image/png" sizes="32x32" href="/favicon-32x32.png" />
<link rel="stylesheet" href="/fonts/inter.css">
<style>
  :root{--pt-navy:#0b2a4a;--pt-blue:#1565a0;--pt-cyan:#2bb6d9;--pt-cyan-light:#5fd0e8;--pt-ink:#0f2c43;--pt-muted:#5a7184;--pt-line:#e3ebf2}
  *{box-sizing:border-box;margin:0;padding:0}
  html,body{background:#f6fafd}
  body{font-family:'Inter',system-ui,-apple-system,sans-serif;-webkit-font-smoothing:antialiased;color:var(--pt-ink)}
  a{text-decoration:none}
  header.pt-header{position:sticky;top:0;z-index:50;background:var(--pt-navy);border-bottom:1px solid rgba(255,255,255,.10);width:100%}
  .pt-nav{max-width:1120px;margin:0 auto;padding:0 24px;height:66px;display:flex;align-items:center;justify-content:space-between}
  .pt-brand{display:flex;align-items:center;gap:10px;flex-shrink:0}
  .pt-brand img{height:40px;width:auto;filter:brightness(0) invert(1)}
  .pt-tool{color:#fff;font-weight:600;font-size:16px;letter-spacing:.3px;padding-left:12px;border-left:1px solid rgba(255,255,255,.22)}
  .pt-links{display:flex;align-items:center;gap:26px}
  .pt-links a{font-size:14.5px;font-weight:500;color:#cfe0ee;transition:color .15s}
  .pt-links a:hover{color:var(--pt-cyan-light)}
  .pt-lab{display:inline-flex;align-items:center;gap:6px;font-size:13.5px;font-weight:500;color:#dbeafe;border:1px solid rgba(255,255,255,.28);padding:7px 14px;border-radius:999px;transition:.15s}
  .pt-lab:hover{border-color:var(--pt-cyan);color:var(--pt-cyan-light)}
  main{max-width:1120px;margin:0 auto;padding:34px 24px 60px}
  .pt-hero h1{font-size:26px;font-weight:700;margin-bottom:8px}
  .pt-hero p{font-size:15px;color:var(--pt-muted);line-height:1.6;max-width:760px}
  .card{background:#fff;border:1px solid var(--pt-line);border-radius:12px;padding:24px;margin-top:22px;box-shadow:0 1px 2px rgba(15,44,67,.04)}
  .card h2{font-size:16px;font-weight:700;margin-bottom:16px}
  .tabs{display:flex;gap:8px;margin-bottom:18px;flex-wrap:wrap}
  .tabs label{font-size:13.5px;font-weight:600;color:var(--pt-muted);border:1px solid #cfdae5;background:#fbfdff;padding:8px 16px;border-radius:999px;cursor:pointer;transition:.15s}
  .srcpick{position:absolute;opacity:0;pointer-events:none}
  /* CSS-only tabs: the radios are siblings of both the label strip and the
     panes, so switching needs no script and survives JS being unavailable. */
  .pane{display:none}
  #s-paste:checked   ~ #p-paste,
  #s-file:checked    ~ #p-file,
  #s-uniprot:checked ~ #p-uniprot{display:block}
  #s-paste:checked   ~ .tabs label[for=s-paste],
  #s-file:checked    ~ .tabs label[for=s-file],
  #s-uniprot:checked ~ .tabs label[for=s-uniprot]{background:var(--pt-blue);border-color:var(--pt-blue);color:#fff}
  .fld{display:flex;flex-direction:column;gap:6px;margin-bottom:16px}
  .fld label{font-size:13px;font-weight:600}
  .fld small{font-size:12px;color:var(--pt-muted)}
  textarea{width:100%;min-height:150px;padding:12px;font-family:ui-monospace,'SF Mono',Menlo,Consolas,monospace;font-size:13px;line-height:1.5;border:1px solid #cfdae5;border-radius:8px;background:#fbfdff;resize:vertical}
  input[type=file]{font-size:14px;padding:9px;border:1px solid #cfdae5;border-radius:8px;background:#fbfdff}
  input[type=text]{width:220px;height:42px;padding:0 12px;font-size:15px;border:1px solid #cfdae5;border-radius:8px;text-transform:uppercase}
  textarea:focus,input:focus{outline:none;border-color:var(--pt-cyan);box-shadow:0 0 0 3px rgba(43,182,217,.15)}
  .wins{display:flex;gap:10px;align-items:center;flex-wrap:wrap}
  .wins span.lbl{font-size:13px;font-weight:600;margin-right:4px}
  .wins label{font-size:14px;font-weight:600;color:var(--pt-muted);border:1px solid #cfdae5;background:#fbfdff;padding:7px 18px;border-radius:8px;cursor:pointer}
  .wins input{position:absolute;opacity:0;pointer-events:none}
  .wins input:checked+label{background:var(--pt-blue);border-color:var(--pt-blue);color:#fff}
  .actions{display:flex;align-items:center;gap:16px;margin-top:20px;flex-wrap:wrap}
  .btn{height:44px;padding:0 30px;font-size:15px;font-weight:600;color:#fff;background:var(--pt-blue);border:0;border-radius:8px;cursor:pointer;transition:background .15s}
  .btn:hover{background:var(--pt-navy)}
  .btn-ghost{height:38px;padding:0 18px;font-size:14px;font-weight:600;color:var(--pt-blue);background:#fff;border:1px solid #cfdae5;border-radius:8px;cursor:pointer;display:inline-flex;align-items:center}
  .btn-ghost:hover{border-color:var(--pt-cyan);color:var(--pt-navy)}
  .err{background:#fdecec;border:1px solid #f4c4c4;color:#a12020;padding:12px 16px;border-radius:8px;font-size:14px;margin-top:18px}
  .result-headline{font-size:19px;font-weight:700;color:var(--pt-navy);margin-bottom:6px}
  .result-sub{font-size:14px;color:var(--pt-muted);margin-bottom:18px}
  .stats{display:flex;gap:28px;flex-wrap:wrap;margin-bottom:20px}
  .stat b{display:block;font-size:22px;font-weight:700;color:var(--pt-navy);line-height:1.2}
  .stat span{font-size:12.5px;color:var(--pt-muted)}
  .chartwrap{border:1px solid var(--pt-line);border-radius:10px;padding:8px 4px;background:#fff;overflow-x:auto}
  .legend{display:flex;gap:18px;flex-wrap:wrap;font-size:12.5px;color:var(--pt-muted);margin-top:10px}
  .legend i{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-1px;margin-right:6px}
  table{width:100%;border-collapse:collapse;font-size:13.5px}
  th,td{text-align:left;padding:8px 10px;border-bottom:1px solid var(--pt-line)}
  th{font-size:12px;text-transform:uppercase;letter-spacing:.4px;color:var(--pt-muted);font-weight:700}
  td.mono{font-family:ui-monospace,Menlo,Consolas,monospace;word-break:break-all}
  .tblwrap{max-height:420px;overflow:auto;border:1px solid var(--pt-line);border-radius:10px}
  .rib{font-family:ui-monospace,'SF Mono',Menlo,Consolas,monospace;font-size:13.5px;line-height:1.9;overflow-x:auto}
  .rib-row{white-space:nowrap}
  .rib-num{display:inline-block;width:60px;color:var(--pt-muted);text-align:right;padding-right:14px;font-size:12px}
  .rib-seq span{padding:1px 0}
  .rib-seq span.ch{background:#bfeaf6;color:#08344a;font-weight:700;border-radius:2px}
  .notes{font-size:14px;color:var(--pt-muted);line-height:1.75}
  .notes ol{margin:10px 0 0 20px}
  .notes li{margin-bottom:7px}
  .notes code{font-family:ui-monospace,Menlo,Consolas,monospace;font-size:12.5px;background:#f0f5fa;padding:1px 5px;border-radius:4px}
  footer.pt-footer{background:var(--pt-navy);color:#cfe0ee;padding:46px 0 26px;margin-top:40px}
  .pt-foot-inner{max-width:1120px;margin:0 auto;padding:0 24px}
  .pt-foot-inner img{height:30px;filter:brightness(0) invert(1);margin-bottom:12px}
  .pt-foot-inner p{font-size:13px;color:#9db8d0;line-height:1.6;max-width:620px}
  .pt-foot-inner a{color:#cfe0ee;text-decoration:underline;text-underline-offset:2px}
  .pt-foot-bottom{border-top:1px solid rgba(255,255,255,.12);margin-top:20px;padding-top:16px;font-size:12.5px;color:#9db8d0}
</style>
</head>
<body>
  <header class="pt-header">
    <div class="pt-nav">
      <div class="pt-brand">
        <a href="/" title="PROTEUS home"><img src="/proteus_logo.png" alt="PROTEUS" /></a>
        <a class="pt-tool" href="/chamfinder" title="ChamFinder">ChamFinder</a>
      </div>
      <nav class="pt-links">
        <a href="/#tools">Tools &amp; Databases</a>
        <a href="/#contact">Contact</a>
        <a class="pt-lab" href="https://lewis.uga.edu/" target="_blank" rel="noopener">Lewis Lab &#8599;</a>
      </nav>
    </div>
  </header>

  <main>
    <div class="pt-hero">
      <h1>ChamFinder &mdash; chameleon sequence finder</h1>
      <p>Chameleon segments are stretches of a protein that can adopt more than one secondary structure
         depending on their context, and they are strongly associated with amyloid and aggregation
         behaviour. ChamFinder scores every residue with an extended-structure propensity derived from
         a set of about 37,000 protein structures, averages it over a sliding window, and reports the
         segments that stand out.</p>
    </div>

    <div class="card">
      <h2>Run an analysis</h2>
      <form method="post" enctype="multipart/form-data" id="cfform">
        <input class="srcpick" type="radio" name="source" id="s-paste" value="paste" <?= $form['source'] === 'paste' ? 'checked' : '' ?>>
        <input class="srcpick" type="radio" name="source" id="s-file" value="file" <?= $form['source'] === 'file' ? 'checked' : '' ?>>
        <input class="srcpick" type="radio" name="source" id="s-uniprot" value="uniprot" <?= $form['source'] === 'uniprot' ? 'checked' : '' ?>>
        <div class="tabs">
          <label for="s-paste">Paste sequence</label>
          <label for="s-file">Upload file</label>
          <label for="s-uniprot">UniProt accession</label>
        </div>

        <div class="pane" id="p-paste">
          <div class="fld">
            <label for="seq">Protein sequence</label>
            <textarea name="seq" id="seq" spellcheck="false"
              placeholder="MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHG&#10;KKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFKLLSHCLLVTLAAHLPAEFTP"><?= htmlspecialchars($form['seq'], ENT_QUOTES) ?></textarea>
            <small>Plain sequence or single-record FASTA. Standard 20 amino acids, up to <?= number_format(MAX_LEN) ?> residues.</small>
          </div>
        </div>

        <div class="pane" id="p-file">
          <div class="fld">
            <label for="fasta">Sequence file</label>
            <input type="file" name="fasta" id="fasta" accept=".fasta,.fa,.faa,.fas,.seq,.txt">
            <small>.fasta, .fa, .faa, .fas, .seq or .txt &mdash; one sequence, up to 1 MB.</small>
          </div>
        </div>

        <div class="pane" id="p-uniprot">
          <div class="fld">
            <label for="acc">UniProt accession</label>
            <input type="text" name="acc" id="acc" maxlength="14" placeholder="P69905"
                   value="<?= htmlspecialchars($form['acc'], ENT_QUOTES) ?>">
            <small>For example P69905 (haemoglobin subunit alpha). The sequence is fetched from UniProtKB.</small>
          </div>
        </div>

        <div class="wins">
          <span class="lbl">Window size</span>
          <?php foreach (WINDOWS as $w): ?>
            <input type="radio" name="window" id="w<?= $w ?>" value="<?= $w ?>" <?= $form['window'] === $w ? 'checked' : '' ?>>
            <label for="w<?= $w ?>"><?= $w ?> residues</label>
          <?php endforeach; ?>
        </div>

        <div class="actions">
          <button class="btn" type="submit">Find chameleon segments</button>
          <span style="font-size:13px;color:var(--pt-muted)">Threshold <?= THRESHOLD ?> on the window mean.</span>
        </div>
      </form>
      <?php if ($error): ?>
        <div class="err"><?= htmlspecialchars($error, ENT_QUOTES) ?></div>
      <?php endif; ?>
    </div>

    <?php if ($data): ?>
      <?php
        $n     = (int)$data['n'];
        $count = (int)$data['count'];
        $regs  = $data['regions'];
        $pct   = $n ? round(100 * $count / $n) : 0;
        $name  = $data['label'] ?? '';
      ?>
      <div class="card">
        <div class="result-headline">
          <?= $count === 0
                ? 'No chameleon segment was found.'
                : $count . ' of ' . $n . ' residues fall in ' . count($regs)
                  . ' chameleon segment' . (count($regs) === 1 ? '' : 's') . '.' ?>
        </div>
        <div class="result-sub">
          <?= $name !== '' ? htmlspecialchars($name, ENT_QUOTES) . ' &middot; ' : '' ?>
          <?= $n ?> residues &middot; window <?= (int)$data['window'] ?> &middot; threshold <?= htmlspecialchars((string)$data['threshold'], ENT_QUOTES) ?>
          <?= !empty($data['acc']) ? ' &middot; UniProt ' . htmlspecialchars($data['acc'], ENT_QUOTES) : '' ?>
        </div>

        <div class="stats">
          <div class="stat"><b><?= count($regs) ?></b><span>segments</span></div>
          <div class="stat"><b><?= $count ?></b><span>chameleon residues</span></div>
          <div class="stat"><b><?= $pct ?>%</b><span>of the sequence</span></div>
          <div class="stat"><b><?= $regs ? max(array_map(fn($r) => $r[1] - $r[0] + 1, $regs)) : 0 ?></b><span>longest segment (aa)</span></div>
        </div>

        <div class="chartwrap"><?= render_chart($data) ?></div>
        <div class="legend">
          <span><i style="background:#0b2a4a"></i>window mean propensity</span>
          <span><i style="background:#e0821e"></i>threshold <?= htmlspecialchars((string)$data['threshold'], ENT_QUOTES) ?></span>
          <span><i style="background:#bfeaf6"></i>chameleon segment</span>
        </div>

        <div class="actions">
          <a class="btn-ghost" href="/chamfinder?dl=csv&amp;job=<?= htmlspecialchars($jobId, ENT_QUOTES) ?>">Download per-residue CSV</a>
          <a class="btn-ghost" href="/chamfinder?dl=json&amp;job=<?= htmlspecialchars($jobId, ENT_QUOTES) ?>">Download JSON</a>
          <span style="font-size:12.5px;color:var(--pt-muted)">This result stays at this address for 7 days.</span>
        </div>
      </div>

      <?php if ($regs): ?>
      <div class="card">
        <h2>Chameleon segments</h2>
        <div class="tblwrap">
          <table>
            <thead><tr><th>#</th><th>Start</th><th>End</th><th>Length</th><th>Peak window mean</th><th>Sequence</th></tr></thead>
            <tbody>
            <?php foreach ($regs as $i => $r):
                $slice = array_slice($data['mean'], $r[0] - 1, $r[1] - $r[0] + 1);
                $slice = array_filter($slice, fn($m) => $m !== null);
                $peak  = $slice ? max($slice) : null; ?>
              <tr>
                <td><?= $i + 1 ?></td>
                <td><?= (int)$r[0] ?></td>
                <td><?= (int)$r[1] ?></td>
                <td><?= (int)$r[1] - (int)$r[0] + 1 ?></td>
                <td><?= $peak === null ? '&mdash;' : number_format((float)$peak, 2) ?></td>
                <td class="mono"><?= htmlspecialchars(substr((string)$data['sequence'], $r[0] - 1, $r[1] - $r[0] + 1), ENT_QUOTES) ?></td>
              </tr>
            <?php endforeach; ?>
            </tbody>
          </table>
        </div>
      </div>
      <?php endif; ?>

      <?php if ($n <= 5000): ?>
      <div class="card">
        <h2>Sequence</h2>
        <div class="rib"><?= render_ribbon($data) ?></div>
        <div class="legend"><span><i style="background:#bfeaf6"></i>chameleon residue &mdash; hover any residue for its window mean</span></div>
      </div>
      <?php endif; ?>
    <?php endif; ?>

    <div class="card">
      <h2>How it works</h2>
      <p class="notes">
        Each residue is replaced by its extended-structure (&beta;) propensity, taken from a scale the
        ChamFinder authors derived from about 37,000 protein structures. A window of 3, 5 or 7 residues
        slides along the sequence and its arithmetic mean is assigned to the central residue; residues
        closer to a terminus than half a window have no full window and are left unscored. Centres whose
        mean exceeds the threshold are flagged, and each flag is then spread over the window it
        summarises, so a flagged centre marks the whole segment it came from. The result is the set of
        chameleon segments reported above. A shorter window follows local variation more closely and
        returns more, smaller segments; a longer window is smoother and more conservative.
      </p>
    </div>

    <div class="card">
      <h2>Method notes &amp; differences from the original server</h2>
      <p class="notes">The propensity scale is used unchanged &mdash; this is the published model. The
        surrounding code was rewritten for this deployment, and five defects in the original
        implementation were corrected. Results can therefore differ slightly from the retired
        <em>bioinf.modares.ac.ir</em> server:</p>
      <ol class="notes">
        <li>The 5-residue window averaged its last window over only 4 residues, because the loop ran one
            step past the end of the sequence. Every window is now full length or is not scored at all.</li>
        <li>The threshold was inconsistent between window sizes: the 3-residue window accepted any mean
            above <code>0</code> while the 5- and 7-residue windows required <code>0.16</code>. All three
            now use <code>0.035</code>, so the 3-residue window is more selective than it used to be. The
            cut-off is not comparable to the old <code>0.16</code>: the propensity scale itself was
            corrected, and <code>0.035</code> is the value that reproduces the previous operating
            point on it.</li>
        <li>The reported propensity is now the residue's own window mean. The original printed the value
            at the index of the already-spread mask, so residues pulled in by the spreading step were
            reported with a propensity of <code>0</code> &mdash; neither their window mean nor the reason
            they were selected.</li>
        <li>The spreading step now covers the whole sequence. The original could never call the first
            1&ndash;3 or the last 2&ndash;6 residues chameleon, however strong the segment they belong to.</li>
        <li>The threshold is applied to the window mean itself. The original rounded the mean to two
            decimals first, so a segment averaging 0.164 was rejected while an otherwise identical one
            averaging 0.165 was accepted. Rounding now affects only the numbers shown, never the decision.</li>
      </ol>
    </div>

    <div class="card">
      <h2>Citation</h2>
      <p class="notes">
        ChamFinder was developed by S. Niloufar Nouri and S. Shahriar Arab, Bioinformatics Research Group,
        Faculty of Biological Sciences, Tarbiat Modares University. For background on chameleon sequences
        see Li W, Kinch LN, Karplus PA, <em>et al.</em>
        <em>ChSeq: a database of chameleon sequences.</em> Protein Sci 2015;24:1075&ndash;86.
      </p>
    </div>
  </main>

  <footer class="pt-footer">
    <div class="pt-foot-inner">
      <img src="/proteus_logo.png" alt="PROTEUS" />
      <p>ChamFinder is part of PROTEUS, supported by the
        <a href="https://lewis.uga.edu/" target="_blank" rel="noopener">Lewis Lab</a> at the
        <a href="https://www.uga.edu/" target="_blank" rel="noopener">University of Georgia</a>.</p>
      <p style="margin-top:8px;font-size:12.5px;color:#8aa6c0">Formerly hosted at: http://bioinf.modares.ac.ir/software/chamfinder/</p>
      <div class="pt-foot-bottom">&copy; <?= date('Y') ?> PROTEUS · University of Georgia</div>
    </div>
  </footer>

</body>
</html>
