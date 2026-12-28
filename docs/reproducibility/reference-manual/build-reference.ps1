param(
  [Parameter(Mandatory=$true)] [string] $Package,
  [Parameter(Mandatory=$true)] [string] $Output,
  [Parameter(Mandatory=$true)] [string] $Scratch,
  [Parameter(Mandatory=$true)] [string] $TectonicCache,
  [string] $R = 'R.exe', [string] $Makeindex = 'makeindex',
  [switch] $Warm
)
$ErrorActionPreference='Stop'
$tool=(Get-Command tectonic -ErrorAction Stop).Source
$env:SURVIC_TECTONIC_EXE=$tool
$env:TECTONIC_CACHE_DIR=$TectonicCache
$env:SURVIC_TEX_WARM=if($Warm){'1'}else{'0'}
$env:MAKEINDEX=(Get-Command $Makeindex -ErrorAction Stop).Source
$env:R_PAPERSIZE='a4'
$env:SURVIC_REF_LAYOUT=$PSScriptRoot
$Package=(Resolve-Path -LiteralPath $Package).Path
$description=Get-Content -Raw -LiteralPath (Join-Path $Package 'DESCRIPTION')
$name=[regex]::Match($description,'(?m)^Package:[ \t]*(\S+)').Groups[1].Value
$version=[regex]::Match($description,'(?m)^Version:[ \t]*(\S+)').Groups[1].Value
if(!$name -or !$version){throw 'Missing Package or Version field in DESCRIPTION'}
$title="$name Reference Manual ($version)"
New-Item -ItemType Directory -Force -Path $Scratch | Out-Null
$Scratch=(Resolve-Path -LiteralPath $Scratch).Path
# Give R a command name to look up, including for checkout paths with spaces.
$adapter='r-tectonic-pdflatex.cmd'
$adapterDir="$Scratch-adapter"
New-Item -ItemType Directory -Force -Path $adapterDir | Out-Null
Copy-Item -LiteralPath (Join-Path $PSScriptRoot $adapter) -Destination $adapterDir -Force
$env:PATH="$adapterDir;$env:PATH"
$env:PDFLATEX=$adapter
& $R CMD Rd2pdf --no-preview --no-clean --force "--title=$title" "--build-dir=$Scratch" "--output=$Output" $Package
if($LASTEXITCODE -ne 0){throw "R CMD Rd2pdf exit code $LASTEXITCODE"}