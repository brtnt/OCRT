# Apply the five C hydrosol tables from the inelastic release after fetch_data.ps1.
# To use a downloaded asset, pass -Archive C:\path\ocrt_hydrosol_2026-12-03.zip.
param([string]$Archive)
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
$inputs = Join-Path $root 'code/OCRT_C/inputs'
$name = 'ocrt_hydrosol_2026-12-03.zip'
$archiveHash = '8614207e4ca741a16b47aadddd8046e94e6649b7a6bb3e5243ed0e978d9bb0bb'
$url = 'https://github.com/brtnt/OCRT/releases/download/inelastic-2026-12-03/' + $name
function Read-Hashes([string]$Path) {
    $map = @{}
    foreach ($line in [IO.File]::ReadLines($Path)) {
        if ($line -match '^([0-9a-f]{64})  (.+)$') {
            $map.Add($Matches[2], $Matches[1])
        } elseif ($line -and -not $line.StartsWith('#')) {
            throw "Invalid checksum line in $Path"
        }
    }
    return $map
}
function Get-Digest([string]$Path) {
    (Get-FileHash -Algorithm SHA256 -LiteralPath $Path).Hash.ToLowerInvariant()
}
$base = Read-Hashes (Join-Path $PSScriptRoot 'MIE_SHA256SUMS_data-v1.txt')
$new = Read-Hashes (Join-Path $PSScriptRoot 'MIE_SHA256SUMS_inelastic-2026-12-03.txt')
if ($new.Count -ne 5) { throw 'Expected five C hydrosol digests.' }
$scratch = Join-Path $inputs ('.hydrosol-' + [guid]::NewGuid().ToString('N'))
$lockPath = Join-Path $inputs '.hydrosol-install.lock'
$lock = [IO.FileStream]::new($lockPath, [IO.FileMode]::OpenOrCreate, [IO.FileAccess]::ReadWrite,
    [IO.FileShare]::None, 4096, [IO.FileOptions]::DeleteOnClose)
$keepBackups = $false
try {
    $pending = @()
    foreach ($rel in ($new.Keys | Sort-Object)) {
        if ($rel -notmatch '^(tsm_ahn|water_iop)/[a-zA-Z0-9_]+\.mie$' -or -not $base.ContainsKey($rel)) {
            throw "Unknown release table: $rel"
        }
        $dst = Join-Path $inputs $rel
        if (-not (Test-Path -LiteralPath $dst -PathType Leaf)) {
            throw "Missing base table $rel. Run scripts\fetch_data.ps1 first."
        }
        $digest = Get-Digest $dst
        if ($digest -eq $new[$rel]) { continue }
        if ($digest -ne $base[$rel]) { throw "Locally modified table: $rel. Preserve it before updating." }
        $pending += $rel
    }
    if ($pending.Count -eq 0) { Write-Output 'All five inelastic C hydrosol tables verified.'; return }
    [IO.Directory]::CreateDirectory($scratch) | Out-Null
    if ($Archive) {
        $zipPath = (Resolve-Path -LiteralPath $Archive).Path
    } else {
        $zipPath = Join-Path $scratch $name
        [Net.ServicePointManager]::SecurityProtocol = [Net.ServicePointManager]::SecurityProtocol -bor [Net.SecurityProtocolType]::Tls12
        Invoke-WebRequest -UseBasicParsing -Uri $url -OutFile $zipPath
    }
    if ((Get-Digest $zipPath) -ne $archiveHash) { throw "SHA-256 mismatch for $name" }
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $zip = [IO.Compression.ZipFile]::OpenRead($zipPath)
    try {
        # Read each exact entry into a flat scratch directory. Entry names do not set destinations.
        if ($zip.Entries.Count -ne $new.Count) { throw 'Unexpected number of files in the release asset.' }
        foreach ($rel in $new.Keys) {
            $entry = $zip.GetEntry($rel)
            if ($null -eq $entry) { throw "Missing archive entry: $rel" }
            $tmp = Join-Path $scratch ([IO.Path]::GetFileName($rel))
            [IO.Compression.ZipFileExtensions]::ExtractToFile($entry, $tmp, $false)
            if ((Get-Digest $tmp) -ne $new[$rel]) { throw "SHA-256 mismatch: $rel" }
        }
    } finally { $zip.Dispose() }
    $applied = [Collections.Generic.List[string]]::new()
    try {
        foreach ($rel in $pending) {
            $dst = Join-Path $inputs $rel
            $tmp = Join-Path $scratch ([IO.Path]::GetFileName($rel))
            if ((Get-Digest $dst) -ne $base[$rel]) { throw "Table changed during installation: $rel" }
            [IO.File]::Replace($tmp, $dst, $tmp + '.previous')
            $applied.Add($rel)
        }
        foreach ($rel in $new.Keys) {
            if ((Get-Digest (Join-Path $inputs $rel)) -ne $new[$rel]) { throw "Installed hash mismatch: $rel" }
        }
    } catch {
        $keepBackups = $true
        foreach ($rel in $applied) {
            $dst = Join-Path $inputs $rel
            $backup = Join-Path $scratch ([IO.Path]::GetFileName($rel) + '.previous')
            if ((Get-Digest $dst) -ne $new[$rel]) { throw "Concurrent change to $dst. Original retained in $backup" }
            [IO.File]::Replace($backup, $dst, $backup + '.failed')
        }
        $keepBackups = $false
        throw
    }
    Write-Output 'Installed and verified five inelastic C hydrosol tables.'
} finally {
    try {
        if (-not $keepBackups -and [IO.Directory]::Exists($scratch)) {
            foreach ($path in [IO.Directory]::EnumerateFiles($scratch)) { [IO.File]::Delete($path) }
            [IO.Directory]::Delete($scratch)
        }
    } finally { $lock.Dispose() }
}
