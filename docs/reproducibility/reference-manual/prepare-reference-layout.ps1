param([Parameter(Mandatory=$true)] [string] $Tex,
      [Parameter(Mandatory=$true)] [string] $Style)
$ErrorActionPreference='Stop'
$marker='\input{survic-reference-style.tex}'
$content=[IO.File]::ReadAllText($Tex)
if(!$content.Contains($marker)){
  $start=$content.IndexOf('\begin{document}',[StringComparison]::Ordinal)
  if($start -lt 0){throw 'Rd2pdf document start not found'}
  $content=$content.Insert($start,$marker+"`n")
  # Rd2pdf does not create local destinations for help in other R packages.
  $external=@{
    'dpik'='KernSmooth/html/dpik.html'
    'p.adjust'='https://search.r-project.org/R/refmans/stats/html/p.adjust.html'
    'stats::bw.nrd0()'='stats/html/bandwidth.html'
    'Surv'='https://search.r-project.org/CRAN/refmans/survival/html/Surv.html'
    'survreg'='survival/html/survreg.html'
    'survreg.distributions'='survival/html/survreg.distributions.html'
  }
  $content=[Regex]::Replace($content,'\\Link[AB]\{([^{}]*)\}\{([^{}]*)\}',{
    param($match)
    $id=$match.Groups[2].Value
    if(!$external.ContainsKey($id)){
      return '\LinkB{'+$match.Groups[1].Value+'}{'+$id+'}'
    }
    $label=$match.Groups[1].Value
    $uri=$external[$id]
    if(!$uri.StartsWith('https://')){
      $uri='https://stat.ethz.ch/R-manual/R-devel/library/'+$uri
    }
    return '\SurvICExternalHelp{'+$uri+'}{'+$label+'}'
  })
  # Preserve visible hyphens in DOI labels and leave the target intact.
  $content=[Regex]::Replace($content,'\{doi:[^{}\r\n]*(?:\\slash\{\}[^{}\r\n]*)?\}',{
    param($match)
    return $match.Value.Replace('\-','-\allowbreak{}')
  })
  [IO.File]::WriteAllText($Tex,$content)
}
Copy-Item -LiteralPath $Style -Destination (Join-Path (Split-Path -Parent $Tex) 'survic-reference-style.tex') -Force
