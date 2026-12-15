$ErrorActionPreference="Stop"
$env:OPENBLAS_NUM_THREADS="1"
if (!(Test-Path research264/tmp5.npz) -or !(Test-Path research265/tmp6.npz) -or !(Test-Path research267/tmpD.npz) -or !(Test-Path research267/tmpR.npz) -or !(Test-Path research267/tmpE.npz)) {
    python -B research267/build.py
    if ($LASTEXITCODE -ne 0) {throw "267 cache build failed"}
}
foreach ($f in "density","budget","filter","forward","price","closure"){
    python -B "goal03r/$f.py"
    if ($LASTEXITCODE -ne 0) { throw "$f failed" }
}
