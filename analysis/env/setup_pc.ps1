# RGNS 分析環境（研究室 PC，Windows）
# 用法：PowerShell 執行  powershell -ExecutionPolicy Bypass -File "<專案資料夾>\analysis\env\setup_pc.ps1"
# 會做的事：建 Python 虛擬環境（%USERPROFILE%\RGNS_tools\venv）、安裝套件、跑統計自我測試。
# SWAT+ 執行檔：請放學生使用的官方 Windows 版（與學生完全相同的版本），
#   複製到 analysis\tools\swatplus-61.0.2.exe
$ErrorActionPreference = "Stop"
$Here  = Split-Path -Parent $PSScriptRoot          # analysis\
$Tools = Join-Path $env:USERPROFILE "RGNS_tools"
New-Item -ItemType Directory -Force -Path $Tools, (Join-Path $env:USERPROFILE "RGNS_runs"), (Join-Path $Here "tools") | Out-Null

$py = Get-Command py -ErrorAction SilentlyContinue
if (-not $py) { Write-Host "請先安裝 Python 3.11 以上：https://www.python.org/downloads/windows/"; exit 1 }
$venv = Join-Path $Tools "venv"
if (-not (Test-Path $venv)) { py -3 -m venv $venv }
& "$venv\Scripts\python.exe" -m pip install -q --upgrade pip
& "$venv\Scripts\python.exe" -m pip install -q -r (Join-Path $Here "env\requirements.txt")
& "$venv\Scripts\python.exe" (Join-Path $Here "tests\test_toolkit.py")

$exe = Join-Path $Here "tools\swatplus-61.0.2.exe"
if (Test-Path $exe) { Write-Host "找到 SWAT+ 執行檔：$exe" }
else { Write-Host "尚未放入 SWAT+ 執行檔：請把學生用的官方版複製到 $exe" }

Write-Host ""
Write-Host "環境完成。之後每次使用："
Write-Host "  cd `"$Here`""
Write-Host "  $venv\Scripts\Activate.ps1"
Write-Host "  copy config.example.toml config.toml   (第一次才需要)"
Write-Host "  python scripts\00_check_data.py"
