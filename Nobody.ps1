#Requires -Version 7
[CmdletBinding()]
param(
    [ValidateSet('Village','Studio','Capture','Walk','ThirdPerson')] [string] $Mode = 'Village',
    [string] $Character = (Join-Path $PSScriptRoot 'out/Resident.nobody'),
    [string] $Village,
    [string] $Resident = $env:NOBODY_RESIDENT,
    [string] $Destination = (Join-Path $PSScriptRoot ('out/EnglandRPG-' + (Get-Date -Format 'yyyyMMdd-HHmmss'))),
    [ValidateRange(1,512)] [int] $Frames = 120,
    [ValidateSet('village','body','portrait','profile','back','stride')]
    [string[]] $Views = @('village','body','portrait','profile','back','stride'),
    [switch] $Validate
)
$ErrorActionPreference = 'Stop'
$characterFile = (Resolve-Path -LiteralPath $Character).Path
if ($Mode -eq 'Studio') {
    & (Join-Path $PSScriptRoot 'build-native/viewer/nobody_viewer.exe') $characterFile | Out-Host
} else {
    $project = Join-Path $PSScriptRoot 'integration/EnglandRPG'
    if (-not $Village) {
        $Village = Join-Path $project 'out/holding/village.json'
        if (-not (Test-Path -LiteralPath $Village)) {
            $Village = Join-Path $PSScriptRoot '../EnglandRPG/out/holding/village.json'
        }
    }
    $site = (Resolve-Path -LiteralPath $Village).Path
    $assets = Split-Path (Split-Path $site)
    $localFit = Join-Path $PSScriptRoot 'out/resident-path.txt'
    if (-not $Resident -and (Test-Path -LiteralPath $localFit -PathType Leaf)) {
        $Resident = (Get-Content -LiteralPath $localFit -Raw).Trim()
    }
    if (-not $Resident) {
        $Resident = Join-Path $assets 'people/second/resident.json'
    }
    $fit = (Resolve-Path -LiteralPath $Resident).Path
    if ($Mode -in 'Capture','Walk') {
        $options = @{ File=$characterFile; Resident=$fit; Village=$site; Destination=$Destination; Validate=$Validate }
        if ($Mode -eq 'Walk') {
            & (Join-Path $project 'tools/nobody.ps1') @options -Walk -Width 1920 -Height 1080
        } else {
            & (Join-Path $project 'tools/nobody.ps1') @options -Frames $Frames -Views $Views
        }
    } else {
        $plants = [IO.Path]::ChangeExtension($site, 'plants.json')
        if (-not $env:ENGLANDRPG_DLSS_DIR) { $env:ENGLANDRPG_DLSS_DIR = Join-Path (Split-Path (Split-Path $site)) 'dlss' }
        $arguments = @(
            $site, '--plantings', $plants, '--view', '--leaf-normals', 'surface', '--micromap', 'auto',
            '--resident', $fit, '--nobody', $characterFile,
            '--dlss', 'quality', '--dlss-model', 'm', '--filmic', '--exposure', '0.95'
        )
        if ($Mode -eq 'ThirdPerson') {
            $arguments += '--third-person'
        } else {
            # Use the actual fitted resident's axes, in metres. The engine has Z up.
            $manifest = Get-Content -LiteralPath $fit -Raw | ConvertFrom-Json
            $x, $y, $z = $manifest.origin
            $angle = $manifest.yaw + 0.2
            $eye = [string]::Format([cultureinfo]::InvariantCulture, '{0},{1},{2}',
                ($x + 3.7 * [Math]::Sin($angle)), ($y - 3.7 * [Math]::Cos($angle)), ($z + 1.17))
            $aim = [string]::Format([cultureinfo]::InvariantCulture, '{0},{1},{2}', $x, $y, ($z + 0.89))
            $arguments += @('--camera', $eye, $aim, '53')
        }
        & (Join-Path $project 'target/release/englandrpg.exe') @arguments | Out-Host
    }
}
if ($LASTEXITCODE) { throw "Renderer exited with code $LASTEXITCODE" }
