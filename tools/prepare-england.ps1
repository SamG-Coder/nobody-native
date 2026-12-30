#Requires -Version 7
[CmdletBinding()]
param(
    [string] $Project = (Join-Path $PSScriptRoot '../integration/EnglandRPG'),
    [string] $DlssSdk = $env:DLSS_SDK,
    [switch] $Build
)
$ErrorActionPreference = 'Stop'
$patch = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../integration/EnglandRPG.patch')).Path
$base = '442add1f8b59ced84ba6c320650320e135a626d3'
$revision = '04c55994b4d56a8b4fc119bf2fb289603dd66779'
if (-not (Test-Path -LiteralPath $Project)) {
    git clone --no-checkout https://github.com/SamG-Coder/EnglandRPG.git $Project
    if ($LASTEXITCODE) { throw 'EnglandRPG clone failed' }
    git -C $Project checkout --detach $revision
    if ($LASTEXITCODE) { throw 'Cannot find pinned EnglandRPG revision' }
}
$projectRoot = (Resolve-Path -LiteralPath $Project).Path
$head = git -C $projectRoot rev-parse HEAD
if ($head -notin @($base, $revision)) {
    throw "Choose a separate EnglandRPG checkout at $revision. No files were changed."
}
if ($head -eq $revision -or (Test-Path -LiteralPath (Join-Path $projectRoot 'src/scene/nobody.rs'))) {
    git -C $projectRoot apply --reverse --check $patch
    if ($LASTEXITCODE) { throw 'Local integration differs from the supplied patch. Check the local diff.' }
    Write-Host 'EnglandRPG has this integration already.'
} else {
    git -C $projectRoot apply --check $patch
    if ($LASTEXITCODE) { throw 'Cannot apply the integration cleanly.' }
    git -C $projectRoot apply $patch
    if ($LASTEXITCODE) { throw 'Integration failed.' }
}
if ($Build) {
    if (-not $DlssSdk) { throw 'Provide -DlssSdk or set DLSS_SDK as described in EnglandRPG docs/running.md.' }
    $env:DLSS_SDK = (Resolve-Path -LiteralPath $DlssSdk).Path
    Push-Location -LiteralPath $projectRoot
    try {
        cargo build --locked --release
        if ($LASTEXITCODE) { throw 'EnglandRPG build failed.' }
    } finally { Pop-Location }
}
