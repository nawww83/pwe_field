# Сборка релизного архива PWE Field одной командой.
#
# Версия берётся из CMakeLists.txt (project(pwe_field VERSION ...)) — тот же
# источник, что и у номера сборки, поэтому вручную дублировать её не нужно.
#
# Пример:
#   pwsh -File tools/release.ps1
#   pwsh -File tools/release.ps1 -SkipSmokeTest
#
# Результат: зашифрованный zip и его sha256 в каталоге релиза (по умолчанию
# C:\Users\naw19\YandexDisk\Shared\pwe_field_last_release), рядом password.txt.
# Старые архивы в каталоге не удаляются.

param(
    [string]$QtBin = "C:\Qt\6.11.1\llvm-mingw_64\bin",
    [string]$MingwBin = "C:\Qt\Tools\llvm-mingw1706_64\bin",
    [string]$NinjaDir = "C:\Qt\Tools\Ninja",
    [string]$ReleaseDir = "C:\Users\naw19\YandexDisk\Shared\pwe_field_last_release",
    [string]$SevenZip = "C:\Program Files\7-Zip\7z.exe",
    [string]$PasswordFile = "",
    [string]$Password = "allpass",
    [switch]$SkipSmokeTest
)

$ErrorActionPreference = "Stop"

$repo = Split-Path -Parent $PSScriptRoot

# --- Версия из единственного источника --------------------------------------
$cmake = Get-Content (Join-Path $repo "CMakeLists.txt") -Raw
if ($cmake -notmatch 'project\s*\(\s*pwe_field\s+VERSION\s+([0-9]+\.[0-9]+\.[0-9]+)') {
    throw "Не удалось прочитать версию проекта из CMakeLists.txt"
}
$version = $Matches[1]
$zipName = "pwe_field_v${version}_bin.zip"
$stageRoot = Join-Path $env:TEMP "opencode\pwe-field-release-$version"
$stageDir = Join-Path $stageRoot "pwe_field_v${version}_bin"
$buildDir = Join-Path $env:TEMP "opencode\pwe-field-release-build"

if (-not $PasswordFile) {
    $PasswordFile = Join-Path $ReleaseDir "password.txt"
}
if (Test-Path $PasswordFile) {
    $password = (Get-Content $PasswordFile -Raw).Trim()
} else {
    $password = $Password
}
if (-not $password) {
    throw "Пустой пароль архива"
}

Write-Host "PWE Field $version" -ForegroundColor Cyan

# --- Сборка ------------------------------------------------------------------
$env:PATH = "$NinjaDir;$QtBin;$MingwBin;" + $env:PATH
$configure = @("-S", $repo, "-B", $buildDir, "-G", "Ninja", "-DCMAKE_BUILD_TYPE=Release",
               "-DCMAKE_PREFIX_PATH=C:/Qt/6.11.1/llvm-mingw_64")
& cmake @configure | Out-Null
if ($LASTEXITCODE -ne 0) { throw "cmake configure failed" }

& cmake --build $buildDir --target apppwe_field
if ($LASTEXITCODE -ne 0) { throw "cmake build failed" }

$exe = Join-Path $buildDir "apppwe_field.exe"
if (-not (Test-Path $exe)) { throw "Не найден $exe" }

# --- staging + windeployqt ---------------------------------------------------
Remove-Item $stageRoot -Recurse -Force -ErrorAction SilentlyContinue
New-Item -ItemType Directory -Force -Path $stageDir | Out-Null
Copy-Item $exe (Join-Path $stageDir "apppwe_field.exe")

# libomp.dll не входит в поставку Qt и не копируется windeployqt.
$libomp = Join-Path $MingwBin "libomp.dll"
if (Test-Path $libomp) {
    Copy-Item $libomp (Join-Path $stageDir "libomp.dll")
} else {
    Write-Warning "Не найден libomp.dll: $libomp"
}

# --qmldir нужен, чтобы windeployqt нашёл импорты Qt Quick из Main.qml и qml/.
# Без --release: windeployqt этой поставки (Qt 6.11.1 llvm-mingw) ошибочно
# считает DLL Qt отладочными и с --release не находит платформенный плагин.
& (Join-Path $QtBin "windeployqt.exe") --no-translations `
    --qmldir $repo (Join-Path $stageDir "apppwe_field.exe")
if ($LASTEXITCODE -ne 0) { throw "windeployqt failed" }

# --- проверка, что собранное приложение запускается --------------------------
if (-not $SkipSmokeTest) {
    $smokeOut = Join-Path $stageRoot "smoke.txt"
    $smokeErr = Join-Path $stageRoot "smoke.err"
    $env:PWE_SMOKE_TEST = "1"
    try {
        $proc = Start-Process -FilePath (Join-Path $stageDir "apppwe_field.exe") -PassThru -Wait `
            -RedirectStandardOutput $smokeOut -RedirectStandardError $smokeErr
    }
    finally {
        Remove-Item Env:PWE_SMOKE_TEST -ErrorAction SilentlyContinue
    }
    if ($proc.ExitCode -ne 0) {
        $err = if (Test-Path $smokeErr) { (Get-Content $smokeErr -Raw).Trim() } else { "" }
        throw "Проверка запуска вернула код $($proc.ExitCode): $err"
    }
}

# --- архив, контрольная сумма ------------------------------------------------
if (-not (Test-Path $SevenZip)) { throw "Не найден 7-Zip: $SevenZip" }
New-Item -ItemType Directory -Force -Path $ReleaseDir | Out-Null
$zip = Join-Path $ReleaseDir $zipName
Remove-Item $zip -Force -ErrorAction SilentlyContinue

Push-Location $stageRoot
try {
    & $SevenZip a -tzip "-p$password" -mem=AES256 -mx=9 $zip "pwe_field_v${version}_bin" | Out-Null
    if ($LASTEXITCODE -ne 0) { throw "7z failed" }
}
finally {
    Pop-Location
}

$hash = (Get-FileHash $zip -Algorithm SHA256).Hash
"$hash *$zipName" | Set-Content -Encoding ASCII "$zip.sha256"

# Пароль рядом с архивом: нужен тому, кто будет распаковывать.
if (-not (Test-Path $PasswordFile)) {
    $password | Set-Content -Encoding ASCII $PasswordFile
}

Write-Host ""
Write-Host "Готово:"
Write-Host "  архив : $zip ($([Math]::Round((Get-Item $zip).Length / 1MB, 1)) МБ)"
Write-Host "  sha256: $hash"
Write-Host "  версия: $version"
