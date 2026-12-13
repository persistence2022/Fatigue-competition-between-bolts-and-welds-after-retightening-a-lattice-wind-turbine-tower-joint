$ErrorActionPreference='Stop'
$ppExecutable=(Get-Item -LiteralPath 'Registry::HKEY_LOCAL_MACHINE\SOFTWARE\Microsoft\Windows\CurrentVersion\App Paths\POWERPNT.EXE' -ErrorAction SilentlyContinue)
if($ppExecutable -and !(Get-Process -Name POWERPNT -ErrorAction SilentlyContinue)){
 $app=$ppExecutable.GetValue('').Trim('"')
 if((Test-Path -LiteralPath $app) -and ([IO.Path]::GetFileName($app) -eq 'POWERPNT.EXE') -and ((Get-Item -LiteralPath $app).VersionInfo.CompanyName -eq 'Microsoft Corporation')){
  $office=Start-Process -FilePath $app -ArgumentList '/AUTOMATION' -WindowStyle Hidden -PassThru
  [void]$office.WaitForInputIdle(12000)
 }
}
$pp=New-Object -ComObject PowerPoint.Application
if($pp.Name -ne 'Microsoft PowerPoint'){throw 'Microsoft PowerPoint is required'}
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
 $notes=$slide.NotesPage.Shapes.Placeholders.Item(2).TextFrame.TextRange
 $notes.Text='Tower elevation and KK geometry follow the structural model. The flange mesh uses 4,754 faces and 5,358 nodes. The plotted pressure increment is the face mean for the retightened state relative to the held state. The window spans 190 mm about bolt 04. Source tables are FLX_faces.csv, FLX_nodes.csv, main_bolt_centres.csv and Rplus_field.csv.'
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

