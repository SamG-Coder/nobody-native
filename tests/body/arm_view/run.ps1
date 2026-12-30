param([string[]] $ExtraSources = @(), [double] $Wrist = -0.742)
$ErrorActionPreference = 'Stop'
Push-Location (Resolve-Path (Join-Path $PSScriptRoot '../../..'))
try {
    $dir = 'build/arm_view'
    New-Item -ItemType Directory -Path $dir -Force | Out-Null
    $sources = @('tests/body/arm_view/preview.cpp','native/body/arms.cpp','native/head/cage.cpp','native/skin/spectrum.cpp','native/common.cpp')
    clang++ -std=c++20 -O2 -ffp-contract=off -Wno-trigraphs -Inative -Ibuild/generated @sources @ExtraSources -o "$dir/preview.exe"
    if ($LASTEXITCODE) { throw 'Compilation failed' }
    & "$dir/preview.exe" "$dir/arms.ppm" $Wrist
    if ($LASTEXITCODE) { throw 'Mesh or preview generation failed' }
    ffmpeg -v error -y -i "$dir/arms.ppm" -vf 'scale=iw/2:ih/2:flags=lanczos' -frames:v 1 -update 1 "$dir/arms.png"
    if ($LASTEXITCODE) { throw 'PNG conversion failed' }
    (Resolve-Path "$dir/arms.png").Path
} finally {
    Pop-Location
}
