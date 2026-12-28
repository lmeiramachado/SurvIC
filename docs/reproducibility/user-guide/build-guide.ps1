param(
  [Parameter(Mandatory=$true)] [string] $Repo,
  [Parameter(Mandatory=$true)] [string] $Output,
  [Parameter(Mandatory=$true)] [string] $TectonicCache,
  [string] $Rendered,
  [string] $Rscript = 'Rscript',
  [string] $Python = 'python',
  [string] $Pandoc = 'pandoc',
  [switch] $Warm
)
$ErrorActionPreference='Stop'
$env:PYTHONUTF8='1'
$env:TECTONIC_CACHE_DIR=$TectonicCache
$Repo=(Resolve-Path -LiteralPath $Repo).Path
New-Item -ItemType Directory -Force -Path $Output | Out-Null
$Output=(Resolve-Path -LiteralPath $Output).Path
if(-not $Rendered){
  $Rendered=Join-Path $Output 'rendered'
  & $Rscript --vanilla "$PSScriptRoot/render-guide.R" $Repo $Rendered
  if($LASTEXITCODE -ne 0){throw 'Rendering the vignette sources failed'}
}
$stem=& $Rscript --vanilla "$PSScriptRoot/write-guide-metadata.R" $Repo "$PSScriptRoot/guide-pages.yaml" "$Output/guide-metadata.yaml"
if($LASTEXITCODE -ne 0){throw 'Reading guide metadata failed'}
$Pandoc=(Get-Command $Pandoc -ErrorAction Stop).Source
& $Python "$PSScriptRoot/build-guide.py" --rendered $Rendered --work $Output --front "$PSScriptRoot/front.html" --template "$PSScriptRoot/guide-template.tex" --metadata "$Output/guide-metadata.yaml" --pandoc $Pandoc --stem $stem
if($LASTEXITCODE -ne 0){throw 'Integrating the rendered vignettes failed'}
Push-Location $Output
try{
  if($Warm){
    & tectonic --untrusted --keep-logs --keep-intermediates "$stem.tex"
  }else{
    & tectonic -C --untrusted --keep-logs --keep-intermediates "$stem.tex"
  }
  if($LASTEXITCODE -ne 0){throw 'Tectonic compilation failed'}
}finally{Pop-Location}