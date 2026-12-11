$ErrorActionPreference='Stop'
$pp=New-Object -ComObject PowerPoint.Application
$work=Join-Path $PSScriptRoot 'engineering_drawing.pptx'
$stem=Join-Path $PSScriptRoot 'Figure_2'
if(@($pp.Presentations|Where-Object {$_.FullName -eq $stem+'.pptx'}).Count -gt 0){throw 'The intended output is in use.'}
$pres=$pp.Presentations.Open($work,-1,0,0)
try{
 $slide=$pres.Slides.Item(1)
 foreach($section in @('A','B','C','D','Layout')){
  $idx=@(for($i=1;$i -le $slide.Shapes.Count;$i++){if($slide.Shapes.Item($i).Name.StartsWith($section+' ')){$i}})
  Write-Output ($section+' '+$idx.Count)
  if ($idx.Count -lt 2){throw "Absent panel $section"}
  $set=$slide.Shapes.Range([object[]]$idx).Group()
  $set.Name=$section+' '+@{A='Tower and elevation';B='KK connections';C='FLX face mesh';D='Pressure change at lock';Layout='Panel separators'}[$section]
 }
 $pres.SaveAs($stem+'.pptx',24)
}finally{$pres.Close()}
$pres=$pp.Presentations.Open($stem+'.pptx',-1,0,0)
try{
 $slide=$pres.Slides.Item(1)
 $tmp=Join-Path $PSScriptRoot ('engineering_'+[guid]::NewGuid().ToString('N'))
 $slide.Export($tmp+'.emf','EMF')
 $bytes=[IO.File]::ReadAllBytes($tmp+'.emf')
 if([BitConverter]::ToUInt32($bytes,48) -ne $bytes.Length){throw 'EMF length mismatch'}
 [IO.File]::Move($tmp+'.emf',$stem+'.emf',$true)
 $slide.Export($tmp+'.png','PNG',2250,1530)
 [IO.File]::Move($tmp+'.png',$stem+'.png',$true)
 $pres.SaveAs($stem+'.pdf',32)
 [ordered]@{app=$pp.Name;version=$pp.Version;build=$pp.Build;grouped_in_native_application=$true;reopened=$true;time=[DateTimeOffset]::Now.ToString('o');top_level=@($slide.Shapes|ForEach-Object {[ordered]@{name=$_.Name;native_group_size=$_.GroupItems.Count}})}|ConvertTo-Json -Depth 5|Set-Content -LiteralPath (Join-Path $PSScriptRoot 'powerpoint_export.json') -Encoding utf8
}finally{$pres.Close()}

