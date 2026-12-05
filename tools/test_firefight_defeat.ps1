param(
    [ValidateSet('firefight_defeat_test','firefight_defeat_lan')][string]$Test='firefight_defeat_test',
    [ValidateSet('33','43')][string]$Backend='43',
    [string]$Compiler='D:/Program Files/msys2/ucrt64/bin/gcc.exe',
    [string]$RaylibRoot='',
    [switch]$Run,
    [switch]$Capture
)
$ErrorActionPreference='Stop'
$root=Split-Path $PSScriptRoot -Parent
Push-Location $root
try {
    if(!$RaylibRoot){$RaylibRoot=".build/raylib-gl$Backend/src"}
    $env:PATH=(Split-Path $Compiler -Parent)+';'+$env:PATH
    New-Item -ItemType Directory -Force '.build' | Out-Null
    $sources=@('weapon_renderer.c','character_renderer.c','duck_renderer.c','net_protocol.c','net_transport.c')+
        (@('callbacks','compress','host','list','packet','peer','protocol','win32') | ForEach-Object {"third_party/enet/$_.c"})
    $output=".build/stair_$Test.exe"
    & $Compiler "tests/$Test.c" @sources '-std=gnu11' '-O0' "-DGRAPHICS_API_OPENGL_$Backend" "-I$RaylibRoot" '-Ithird_party/enet/include' "-L$RaylibRoot" '-lraylib' '-lopengl32' '-lgdi32' '-lwinmm' '-lws2_32' '-lpthread' '-lm' '-o' $output
    if($LASTEXITCODE){throw "Compile failed ($LASTEXITCODE)"}
    if($Run){
        if($Test -eq 'firefight_defeat_lan'){throw 'Run the LAN executable in separate host and client processes.'}
        $previous=$env:FFLOSS_CAPTURE
        try{
            if($Capture){$env:FFLOSS_CAPTURE='1'}else{Remove-Item Env:FFLOSS_CAPTURE -ErrorAction SilentlyContinue}
            & $output '--physics=cpu-st'
            if($LASTEXITCODE){throw "Test failed ($LASTEXITCODE)"}
        }finally{$env:FFLOSS_CAPTURE=$previous}
    }
} finally {Pop-Location}
