#Requires -Version 7
[CmdletBinding()]
param(
    [Parameter(Mandatory, Position=0)] [string] $Destination,
    [switch] $CheckSources
)
$ErrorActionPreference = 'Stop'
$path = (Resolve-Path -LiteralPath $Destination).Path
$manifest = Get-Content -Raw -LiteralPath (Join-Path $path 'capture.json') | ConvertFrom-Json -AsHashtable
$report = Get-Content -Raw -LiteralPath (Join-Path $path 'frames/report.json') | ConvertFrom-Json -AsHashtable
$route = Get-Content -Raw -LiteralPath (Join-Path $path 'route.json') | ConvertFrom-Json -AsHashtable -NoEnumerate
function Assert-FileDigest([string]$File, [string]$Expected) {
    if ((Get-FileHash -Algorithm SHA256 -LiteralPath $File).Hash -ne $Expected) { throw "File changed since capture. $File" }
}
if ($CheckSources) {
    foreach ($inputFile in $manifest.source) { Assert-FileDigest $inputFile.Path $inputFile.Hash }
}
if ($report.frames.Count -ne $route.Count -or -not $route.Count) { throw 'Incomplete render' }
if ($report.device -ne $manifest.device -or $report.width -ne $manifest.output[0] -or $report.height -ne $manifest.output[1]) {
    throw 'Renderer report and manifest disagree'
}
foreach ($asset in $manifest.outfit) {
    if (-not ($report.parts -like "Resident | * | $asset | *")) { throw "Missing fitted item $asset" }
}
foreach ($part in 'Skin','Eyes','Hair & beard','Other surfaces') {
    if (-not ($report.parts -like "Nobody | $part | *")) { throw "Missing native $part" }
}
for ($i=0; $i -lt $route.Count; $i++) {
    $step = $report.frames[$i].step
    if ($route[$i].cut -ne $step.cut -or [Math]::Abs($route[$i].time.wind - $step.time.wind) -gt 0.00001) {
        throw "Replay diverged from the supplied route at frame $i"
    }
}
foreach ($shot in $manifest.shots.GetEnumerator()) {
    $entry = $shot.Value
    if ($shot.Key -eq 'walk') {
        $file = Join-Path $path 'walk.mp4'
        Assert-FileDigest $file $entry.sha256
        if ($entry.frames -ne $route.Count) { throw 'Missing walk frames' }
        for ($i=0; $i -lt $route.Count; $i++) {
            if ($route[$i].cut -ne ($i -eq 0) -or [Math]::Abs($route[$i].time.wind - $i/$entry.fps) -gt 1e-6) {
                throw "Unexpected walk time or cut at frame $i"
            }
        }
        $decoded = & ffprobe -v error -count_frames -select_streams v:0 -show_entries stream=width,height,nb_read_frames,avg_frame_rate -of json $file | ConvertFrom-Json
        $video = $decoded.streams[0]
        if ($LASTEXITCODE -or $video.width -ne $report.width -or $video.height -ne $report.height -or
            [int]$video.nb_read_frames -ne $route.Count -or $video.avg_frame_rate -ne "$($entry.fps)/1") {
            throw 'Decoded walk differs from the recorded frames'
        }
    } else {
        $frame = Join-Path $path ('frames/{0:d5}.png' -f $entry.frame)
        Assert-FileDigest $frame $entry.sha256
        Assert-FileDigest (Join-Path $path ($shot.Key + '.png')) $entry.sha256
    }
}
"Verified $($manifest.shots.Count) outputs, $($route.Count) replay frames and $($manifest.outfit.Count) resident assets on $($report.device)."
