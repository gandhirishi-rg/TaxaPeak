# =============================================================================
#  Tests for setup\shortcut.ps1 that touch no real shortcut: the shortcuts go to
#  temporary folders (-Places), the logo copy to a temporary LOCALAPPDATA, and
#  Windows' shortcut object (WScript.Shell) is replaced by a stand-in that keeps
#  each "shortcut" as a small text file. Runs with PowerShell 7 (pwsh, also on
#  Linux) or Windows PowerShell:
#      pwsh -NoProfile -File tests/test_shortcut.ps1
# =============================================================================
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
$tmp = Join-Path ([System.IO.Path]::GetTempPath()) ('tp_shortcut_' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $tmp -Force | Out-Null
$script:fails = 0; $script:n = 0
function Check([string]$what, [bool]$ok) {
  $script:n++
  if ($ok) { Write-Host "  ok      $what" } else { $script:fails++; Write-Host "  FAILED  $what" }
}

# a copy of TaxaPeak's files that the script needs
$tp = Join-Path $tmp 'TaxaPeak'
New-Item -ItemType Directory -Path (Join-Path $tp 'setup'), (Join-Path $tp 'app/www') -Force | Out-Null
Copy-Item (Join-Path $root 'setup/shortcut.ps1') (Join-Path $tp 'setup/shortcut.ps1')
Copy-Item (Join-Path $root 'app/www/taxapeak.ico') (Join-Path $tp 'app/www/taxapeak.ico')
Set-Content -Path (Join-Path $tp 'Start_TaxaPeak.bat') -Value '@echo off'
$script = Join-Path $tp 'setup/shortcut.ps1'
$desk = Join-Path $tmp 'Desktop'; $menu = Join-Path $tmp 'Programs'
New-Item -ItemType Directory -Path $desk, $menu -Force | Out-Null
$env:LOCALAPPDATA = Join-Path $tmp 'LocalAppData'

# the stand-in for WScript.Shell: CreateShortcut(path) gives an object with Save()
function New-Object {
  param([string]$TypeName = '', [string]$ComObject = '')
  if ($ComObject -ne 'WScript.Shell') { throw "unexpected object $TypeName $ComObject" }
  $shell = [pscustomobject]@{}
  $shell | Add-Member -MemberType ScriptMethod -Name CreateShortcut -Value {
    param($path)
    $l = [pscustomobject]@{ FullName = $path; TargetPath = ''; WorkingDirectory = ''; Description = ''; IconLocation = ',0'; WindowStyle = 1 }
    if (Test-Path $path) {
      $j = Get-Content -Path $path -Raw | ConvertFrom-Json
      foreach ($k in 'TargetPath', 'WorkingDirectory', 'Description', 'IconLocation', 'WindowStyle') { $l.$k = $j.$k }
    }
    $l | Add-Member -MemberType ScriptMethod -Name Save -Value {
      $this | Select-Object TargetPath, WorkingDirectory, Description, IconLocation, WindowStyle | ConvertTo-Json | Set-Content -Path $this.FullName
    }
    $l
  }
  $shell
}
function Get-Link([string]$path) { Get-Content -Path $path -Raw | ConvertFrom-Json }
function Get-Sha([string]$path) { (Get-FileHash -Path $path -Algorithm SHA256).Hash.ToLower() }

Write-Host '== setup\shortcut.ps1 (stand-in shortcuts, temporary folders) =='
$target = Join-Path $tp 'Start_TaxaPeak.bat'
$hash = Get-Sha (Join-Path $tp 'app/www/taxapeak.ico')
$copy = Join-Path $env:LOCALAPPDATA ('TaxaPeak/icons/taxapeak-' + $hash.Substring(0, 8) + '.ico')

# 1. the setup makes both shortcuts, with a copy of the logo named by its fingerprint
& $script -Places $desk, $menu -Log (Join-Path $tmp 'log1.txt')
$code1 = $LASTEXITCODE
$d = Get-Link (Join-Path $desk 'TaxaPeak.lnk'); $m = Get-Link (Join-Path $menu 'TaxaPeak.lnk')
Check 'the setup makes the Desktop and the Start-menu shortcut' ((Test-Path (Join-Path $desk 'TaxaPeak.lnk')) -and (Test-Path (Join-Path $menu 'TaxaPeak.lnk')) -and $code1 -eq 0)
Check 'both start this TaxaPeak folder, minimised, from the TaxaPeak folder' (($d.TargetPath -eq $target) -and ($m.TargetPath -eq $target) -and ($d.WorkingDirectory -eq $tp) -and ($d.WindowStyle -eq 7))
Check 'the logo is a copy in the profile, named by its fingerprint, the same bytes' ((Test-Path $copy) -and ((Get-Sha $copy) -eq $hash) -and ($copy -like '*taxapeak-f929ce0b.ico'))
Check 'both shortcuts show that copy of the logo' (($d.IconLocation -eq "$copy,0") -and ($m.IconLocation -eq "$copy,0"))
$log1 = Get-Content -Path (Join-Path $tmp 'log1.txt') -Raw
Check 'the log says where the logo is and where the shortcuts are' (($log1 -match [regex]::Escape($copy)) -and ($log1 -match "Shortcut 'TaxaPeak' made in"))

# 2. a second run uses the same copy (nothing new is written)
$t0 = (Get-Item $copy).LastWriteTimeUtc
Start-Sleep -Milliseconds 1100
& $script -Places $desk, $menu -Log (Join-Path $tmp 'log2.txt')
Check 'a second run keeps the same copy of the logo' (((Get-Item $copy).LastWriteTimeUtc -eq $t0) -and ((Get-Link (Join-Path $desk 'TaxaPeak.lnk')).IconLocation -eq "$copy,0"))

# 3. -Repair: a shortcut of an earlier version (logo inside the TaxaPeak folder) gets the copy
$old = Get-Link (Join-Path $desk 'TaxaPeak.lnk'); $old.IconLocation = (Join-Path $tp 'app/www/taxapeak.ico') + ',0'; $old.Description = 'kept'
$old | ConvertTo-Json | Set-Content -Path (Join-Path $desk 'TaxaPeak.lnk')
& $script -Repair -Places $desk, $menu -Log (Join-Path $tmp 'log3.txt')
$r = Get-Link (Join-Path $desk 'TaxaPeak.lnk')
Check 'at start, an old shortcut of this folder gets the copy of the logo' ($r.IconLocation -eq "$copy,0")
Check 'and nothing else of it is changed' (($r.Description -eq 'kept') -and ($r.TargetPath -eq $target))
Check 'the log says so' ((Get-Content -Path (Join-Path $tmp 'log3.txt') -Raw) -match 'brought up to date')

# 4. -Repair leaves a shortcut to another TaxaPeak folder alone, and makes no new shortcut
$other = [pscustomobject]@{ TargetPath = 'X:\Other\TaxaPeak\Start_TaxaPeak.bat'; WorkingDirectory = 'X:\Other\TaxaPeak'; Description = 'other'; IconLocation = 'X:\Other\TaxaPeak\app\www\taxapeak.ico,0'; WindowStyle = 7 }
$other | ConvertTo-Json | Set-Content -Path (Join-Path $desk 'TaxaPeak.lnk')
$empty = Join-Path $tmp 'Empty'; New-Item -ItemType Directory -Path $empty -Force | Out-Null
& $script -Repair -Places $desk, $empty -Log (Join-Path $tmp 'log4.txt')
$o = Get-Link (Join-Path $desk 'TaxaPeak.lnk')
Check 'at start, a shortcut that starts another TaxaPeak folder is left as it is' (($o.IconLocation -eq $other.IconLocation) -and ($o.TargetPath -eq $other.TargetPath))
Check 'at start, no shortcut is made where there was none' (-not (Test-Path (Join-Path $empty 'TaxaPeak.lnk')))
Check 'the log says nothing changed' ((Get-Content -Path (Join-Path $tmp 'log4.txt') -Raw) -match 'nothing changed')

# 5. a new logo gets a new name, so Windows has never drawn it before
[byte[]]$b = [System.IO.File]::ReadAllBytes((Join-Path $tp 'app/www/taxapeak.ico')); $b[$b.Length - 1] = $b[$b.Length - 1] -bxor 1
[System.IO.File]::WriteAllBytes((Join-Path $tp 'app/www/taxapeak.ico'), $b)
$hash2 = Get-Sha (Join-Path $tp 'app/www/taxapeak.ico')
& $script -Places $desk, $menu -Log (Join-Path $tmp 'log5.txt')
$nl = Get-Link (Join-Path $menu 'TaxaPeak.lnk')
Check 'a changed logo is copied under a new name and the shortcuts point to it' (($hash2 -ne $hash) -and ($nl.IconLocation -like ('*taxapeak-' + $hash2.Substring(0, 8) + '.ico,0')) -and (Test-Path $copy))

# 6. no logo file: the shortcut is still made (standard icon), and the log says why
Remove-Variable b
Move-Item (Join-Path $tp 'app/www/taxapeak.ico') (Join-Path $tmp 'moved.ico')
& $script -Places $empty -Log (Join-Path $tmp 'log6.txt')
Check 'without the logo file the shortcut is still made, and the log says so' ((Test-Path (Join-Path $empty 'TaxaPeak.lnk')) -and ((Get-Content -Path (Join-Path $tmp 'log6.txt') -Raw) -match 'is missing'))

# 7. the script deletes nothing and changes no Windows setting
$text = Get-Content -Path (Join-Path $root 'setup/shortcut.ps1') -Raw
Check 'the script deletes nothing and writes no Windows setting' (-not ($text -match 'Remove-Item|reg(\.exe)? add|Set-ItemProperty|New-ItemProperty|Set-ExecutionPolicy|schtasks'))

try { Remove-Item -Path $tmp -Recurse -Force } catch { }
Write-Host ''
if ($script:fails) { Write-Host "$($script:fails) of $($script:n) checks FAILED"; exit 1 } else { Write-Host "All $($script:n) checks passed."; exit 0 }
