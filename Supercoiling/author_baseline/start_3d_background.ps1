param(
    [string]$RunName = "source3d_fullcycle_persistent_20261109"
)
$ErrorActionPreference = "Stop"
if ($RunName -notmatch '^[a-zA-Z0-9_]+$') { throw "Use a simple unique run name" }
$taskRepoRoot = (Resolve-Path (Join-Path $PSScriptRoot "../..")).Path
$taskCacheRoot = (Resolve-Path (Join-Path $taskRepoRoot ".cache")).Path
$taskOutputPath = Join-Path $taskCacheRoot $RunName
if (Test-Path -LiteralPath $taskOutputPath) { throw "Output already exists: choose a new run name" }
$taskStdoutPath = Join-Path $taskCacheRoot ($RunName + ".stdout.txt")
$taskStderrPath = Join-Path $taskCacheRoot ($RunName + ".stderr.txt")
$taskArguments = @(
    "--exec", "env", "OPENBLAS_NUM_THREADS=1",
    "/root/.cache/advbiophys/venv/bin/python",
    "Supercoiling/author_baseline/run_3d_pilot.py",
    "--input", ".cache/baseline1d_20261109/source_run_1d.h5",
    "--frames", "4800", "--save-every", "60", "--allow-full-cycle",
    "--output", (".cache/" + $RunName)
)
$taskProcess = Start-Process -FilePath "wsl.exe" -ArgumentList $taskArguments -WorkingDirectory $taskRepoRoot -WindowStyle Hidden -RedirectStandardOutput $taskStdoutPath -RedirectStandardError $taskStderrPath -PassThru
$taskReceipt = @{
    windows_pid = $taskProcess.Id
    run_name = $RunName
    output_path = $taskOutputPath
    stdout_path = $taskStdoutPath
    stderr_path = $taskStderrPath
    started_utc = [DateTime]::UtcNow.ToString("o")
    status = "launched_not_complete"
}
$taskReceipt | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $taskCacheRoot ($RunName + ".launch.json")) -Encoding utf8
$taskReceipt | ConvertTo-Json
