param([ValidateSet('1')][string]$Figure='1')
$ErrorActionPreference='Stop'
$base=$PSScriptRoot
function Convert-ColourValue([string]$code){
 if($code -notmatch '^[A-Fa-f0-9]{6}$'){throw ('Invalid colour '+$code)}
 return [Convert]::ToInt32($code.Substring(0,2),16)+256*[Convert]::ToInt32($code.Substring(2,2),16)+65536*[Convert]::ToInt32($code.Substring(4,2),16)
}
function Set-NativeLine($it,$o) {
 if ($o.stroke -eq 'none'){$it.Line.Visible=0;return}
 $it.Line.Visible=-1
 $it.Line.ForeColor.RGB=Convert-ColourValue $o.stroke
 $it.Line.Weight=[single]$o.lw
 $it.Line.DashStyle=1
 if($o.dash){$it.Line.DashStyle=4}
 if($o.arrow -ge 1){$it.Line.EndArrowheadStyle=2;$it.Line.EndArrowheadWidth=2;$it.Line.EndArrowheadLength=2}
 if($o.arrow -eq 2){$it.Line.BeginArrowheadStyle=2;$it.Line.BeginArrowheadWidth=2;$it.Line.BeginArrowheadLength=2}
}
function Close-OwnedPresentation($owner,$presentation) {
 $ownedName=$presentation.FullName
 for ($retry=0;$retry -lt 4;$retry++){
  try {$presentation.Close();return}
  catch {
   $exists=@($owner.Presentations|Where-Object {$_.FullName -eq $ownedName}).Count
   if($exists -eq 0){return}
   if($retry -eq 3){throw}
   Start-Sleep -Milliseconds 300
  }
 }
}
$types=@{rect=1;oval=9;diamond=4;triangle=7;rightTriangle=8}
$draw=@(1)
if($Figure -ne 'all'){$draw=@([int]$Figure)}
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
if($pp.Name -ne 'Microsoft PowerPoint'){ throw 'PowerPoint unavailable'}
foreach ($j in $draw){
 $name='Figure_'+$j
 $src=Join-Path $base ($name+'_drawing.json')
 $spec=Get-Content -LiteralPath $src -Encoding utf8 -Raw|ConvertFrom-Json -Depth 12
 $dest=Join-Path $base $name
 if(@($pp.Presentations|Where-Object {$_.FullName -eq ($dest+'.pptx')}).Count -gt 0){throw 'A target presentation is open. Preserve the current file.'}
 $pres=$pp.Presentations.Open((Join-Path $base 'geometry.pptx'),-1,0,0)
 try{
  $pres.PageSetup.SlideWidth=[single]$spec.width_pt
  $pres.PageSetup.SlideHeight=[single]$spec.height_pt
  if($j -eq 1){$slide=$pres.Slides.Item(1)}else{$slide=$pres.Slides.Add(1,12)}
  $slide.FollowMasterBackground=0
  $slide.Background.Fill.Solid()
  $slide.Background.Fill.ForeColor.RGB=16777215
  $checks=@()
  foreach($g in $spec.groups){
   $ids=@()
   foreach($o in $g.objects){
    if($o.type -eq 'native'){
     $s=$slide.Shapes.Item([string]$o.key)
     $s.ZOrder(0)
    }elseif($o.type -eq 'text'){
     $s=$slide.Shapes.AddTextbox(1,[single]$o.x,[single]$o.y,[single]$o.w,[single]$o.h)
     $s.Line.Visible=0;$s.Fill.Visible=0
     $tf=$s.TextFrame
     $tf.AutoSize=0;$tf.WordWrap=0
     $tf.MarginLeft=0;$tf.MarginRight=0;$tf.MarginTop=0;$tf.MarginBottom=0
     $tf.VerticalAnchor=3
     $r=$tf.TextRange
     $r.Text=[string]$o.text
     $r.Font.Name='Times New Roman'
     $r.Font.NameFarEast='Times New Roman'
     $r.LanguageID=1033
     $r.Font.NameOther='Times New Roman'
     $r.Font.NameAscii='Times New Roman'
     $r.Font.NameComplexScript='Times New Roman'
     $r.Font.Size=[single]$o.size
     $r.Font.Bold=if($o.bold){-1}else{0}
     $r.Font.Color.RGB=Convert-ColourValue $o.color
     $r.ParagraphFormat.Alignment=[int]$o.align
     $r.ParagraphFormat.Bullet.Visible=0
     $r.ParagraphFormat.SpaceBefore=0
     $r.ParagraphFormat.SpaceAfter=0
     $checks+=[ordered]@{name=$o.name;text=$r.Text;left=$r.BoundLeft;top=$r.BoundTop;width=$r.BoundWidth;height=$r.BoundHeight;box_width=$o.w;box_height=$o.h}
    }elseif($o.type -eq 'connector'){
     $s=$slide.Shapes.AddConnector(1,[single]$o.x,[single]$o.y,[single]$o.x2,[single]$o.y2)
     Set-NativeLine $s $o
    }elseif($o.type -eq 'shape'){
     $s=$slide.Shapes.AddShape($types[$o.geometry],[single]$o.x,[single]$o.y,[single]$o.w,[single]$o.h)
     if($o.fill -eq 'none'){$s.Fill.Visible=0}else{$s.Fill.Visible=-1;$s.Fill.Solid();$s.Fill.ForeColor.RGB=Convert-ColourValue $o.fill}
     if($o.rotation -ne 0){$s.Rotation=[single]$o.rotation}
     Set-NativeLine $s $o
    }else{throw 'Unknown object'}
    if($o.type -eq 'native'){$s.Name=$o.key}else{$s.Name=$o.name}
    if($o.type -ne 'native'){$s.Shadow.Visible=0}
    $ids+=$s.Name
   }
   if ($ids.Count -gt 1){
    $bundle=$slide.Shapes.Range([object[]]$ids).Group()
    $bundle.Name=$g.name
   }
  }
  $nt=$slide.NotesPage.Shapes.Placeholders.Item(2).TextFrame.TextRange
  $nt.Text=Get-Content -LiteralPath (Join-Path $base 'notes.txt') -Raw -Encoding utf8
  $nt.Font.Name='Times New Roman'
  $nt.Font.NameFarEast='Times New Roman'
  $nt.Font.Size=12
  $pres.SaveAs(($dest+'.pptx'),24)
  Close-OwnedPresentation $pp $pres
  $pres=$null
  $package=[IO.Compression.ZipFile]::Open(($dest+'.pptx'),[IO.Compression.ZipArchiveMode]::Update)
  try {
    foreach($part in @('docProps/core.xml','docProps/app.xml')){
      $partEntry=$package.GetEntry($part)
      $reader=[IO.StreamReader]::new($partEntry.Open())
      try{[xml]$xml=$reader.ReadToEnd()}finally{$reader.Dispose()}
      foreach($child in @($xml.DocumentElement.ChildNodes)){
        if($child.LocalName -in @('lastModifiedBy','revision','created','modified','lastPrinted','Company','Manager','TotalTime','Template')){
          [void]$xml.DocumentElement.RemoveChild($child)
        }elseif($child.LocalName -eq 'creator'){$child.InnerText=''}
      }
      $partEntry.Delete()
      $stream=$package.CreateEntry($part).Open()
      try{$xml.Save($stream)}finally{$stream.Dispose()}
    }
  } finally {$package.Dispose()}


  $pres=$pp.Presentations.Open(($dest+'.pptx'),-1,0,0)
  if($pres.Slides.Count -ne 1){throw 'Expected one sheet'}
  $slide=$pres.Slides.Item(1)
  $scratch=Join-Path $base ($name+'_'+[guid]::NewGuid().ToString('N'))
  $slide.Export(($scratch+'.emf'),'EMF')
  $bytes=[IO.File]::ReadAllBytes($scratch+'.emf')
  if([BitConverter]::ToUInt32($bytes,48) -ne $bytes.Length){throw 'EMF byte count mismatch'}
  [IO.File]::Move(($scratch+'.emf'),($dest+'.emf'),$true)
  $slide.Export(($scratch+'.png'),'PNG',2400,[int](2400*$spec.height_pt/$spec.width_pt))
  [IO.File]::Move(($scratch+'.png'),($dest+'.png'),$true)
  $pres.SaveAs(($dest+'.pdf'),32)
  $audit=[ordered]@{created_by=$pp.Name;version=$pp.Version;build=$pp.Build;date=[DateTimeOffset]::Now.ToString('o');figure=$j;width_pt=$pres.PageSetup.SlideWidth;height_pt=$pres.PageSetup.SlideHeight;top_level_objects=$slide.Shapes.Count;reopened=$true;spec_sha256=(Get-FileHash $src).Hash;text_bounds=$checks}
  $audit|ConvertTo-Json -Depth 7|Set-Content -LiteralPath ($dest+'_powerpoint.json') -Encoding utf8
  Write-Output ($name+' generated in '+$pp.Name+' '+$pp.Version+' groups '+$slide.Shapes.Count+' text items '+$checks.Count)
 }finally{if($null -ne $pres){$pres.Saved=-1;Close-OwnedPresentation $pp $pres}}
}

