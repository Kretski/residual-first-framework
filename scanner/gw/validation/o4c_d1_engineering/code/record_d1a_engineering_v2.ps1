[CmdletBinding()]
param(
    [string]$Repo = "D:\research\rff_k4_b2_20261122_042506\residual-first-framework",
    [string]$Audit = "D:\research\O4c_Independent_Validation\audit",
    [string]$ReviewFile = "$HOME\Downloads\D1A_ENGINEERING_REVIEW_AND_PILOT_DRAFT_v0.3.md",
    [string]$AddendumFile = "$HOME\Downloads\O4c-1A_ADDENDUM_A1_v0.3_DRAFT.md",
    [switch]$CommitLocal
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
function Assert-True([bool]$Condition, [string]$Message) {
    if (!$Condition) { throw $Message }
}
function Hash([string]$Path) {
    return (Get-FileHash -LiteralPath $Path -Algorithm SHA256 -ErrorAction Stop).Hash.ToLowerInvariant()
}
function Read-Json([string]$Path) {
    return (Get-Content -LiteralPath $Path -Raw -ErrorAction Stop | ConvertFrom-Json)
}
function Git-Checked {
    $out = & git -C $Repo @args
    if ($LASTEXITCODE -ne 0) { throw ("git failed: " + ($args -join ' ')) }
    return $out
}

$freeze = Join-Path $Audit 'D1A_readiness_freeze_v1'
$report = Join-Path $Audit 'D1A_readiness_v1.json'
$files = [ordered]@{
    'd1_pool_plan_v1.py' = '28f6153517dec90ba10cb82737cbab77198d8d8df127c498f5e67e7810cf735c'
    'd1_capacity_probe_v1.py' = 'b8416a560dc787a0f77604997f3fbc2f254f36dc8c548168b47911988757f6bc'
    'd1_capacity_nyquist_replay_v1.py' = '1b0f1ec2e66f226069b7a4fb0dfca100ab992cf79d760b4a007737cec1adfd84'
    'd1_eob_convergence_v1.py' = '441ff1b0c3b78f3344d22be761dcaa592bf77eeeeeebb579c43d2b6dc7fd0205'
    'd1_eob_phase_diagnostic_v1.py' = '3a167a3215b7a24a42c5d8885b8c6d629430582f72abf579c89e46eb12871433'
    'd1a_readiness_v1.py' = '702ccac4e548019da80cc39a056b48f19a89834edc3bb2c200e01d6066fd36b4'
}
foreach ($name in $files.Keys) {
    Assert-True ((Hash (Join-Path $freeze $name)) -eq $files[$name]) "Code hash mismatch: $name"
}
Assert-True ((Hash $ReviewFile) -eq 'c6f16565e4778dfcda8204ada377ae53377b75eb85ba6e22d3760000b0e03960') 'Review document hash mismatch'
Assert-True ((Hash $AddendumFile) -eq '8e6a28be81496f3ef360878f52df618069dc219c0ce5c5bd52f704de99fb9307') 'Addendum document hash mismatch'
Assert-True ((Hash $report) -eq 'c3d1c70ce367ef730746e4a0c603ec82476b8b971ab6994564f8a863c5e9690e') 'Readiness report differs from reviewed SHA-256'
Assert-True ((Get-Item -LiteralPath $report).Length -eq 739477) 'Readiness report size mismatch'

$planPath = Join-Path $freeze 'D1_pool_plan_v1.json'
$phasePath = Join-Path $freeze 'D1_eob_phase_diagnostic_v1.json'
$convPath = Join-Path $freeze 'D1_eob_convergence_v1.json'
$replayPath = Join-Path $freeze 'D1_capacity_nyquist_replay_v1.json'
$probePath = Join-Path $Audit 'D1_capacity_probe_v1.json'
$r = Read-Json $report
$ph = Read-Json $phasePath
$cv = Read-Json $convPath
$rp = Read-Json $replayPath
$pr = Read-Json $probePath
$pl = Read-Json $planPath
$historicalCommit = 'a6486bd4fc2047224cf193773a021ee8cb005ba1'

Assert-True ($r.status -eq 'D1A_TIMING_AND_PREFIX_REPLAY_COMPLETE_REVIEW_REQUIRED') 'Readiness not complete'
Assert-True (@($r.blockers).Count -eq 0) 'Readiness blockers present'
Assert-True ($r.script_sha256 -eq $files['d1a_readiness_v1.py']) 'Result/code mismatch'
Assert-True ($r.input_sha256.plan -eq (Hash $planPath)) 'Plan lineage mismatch'
Assert-True ($r.input_sha256.phase -eq (Hash $phasePath)) 'Phase lineage mismatch'
Assert-True ($pl.script_sha256 -eq $files['d1_pool_plan_v1.py']) 'Planner lineage mismatch'
Assert-True ($ph.script_sha256 -eq $files['d1_eob_phase_diagnostic_v1.py']) 'Phase code mismatch'
Assert-True ($ph.input_sha256.plan -eq (Hash $planPath)) 'Phase/plan lineage mismatch'
Assert-True ($ph.input_sha256.convergence -eq (Hash $convPath)) 'Convergence lineage mismatch'
Assert-True ($ph.input_sha256.replay -eq (Hash $replayPath)) 'Phase/replay lineage mismatch'
Assert-True ($cv.script_sha256 -eq $files['d1_eob_convergence_v1.py']) 'Convergence code mismatch'
Assert-True ($cv.plan_sha256 -eq (Hash $planPath)) 'Convergence/plan lineage mismatch'
Assert-True ($cv.replay_sha256 -eq (Hash $replayPath)) 'Convergence/replay lineage mismatch'
Assert-True ($rp.script_sha256 -eq $files['d1_capacity_nyquist_replay_v1.py']) 'Replay code mismatch'
Assert-True ($rp.plan_sha256 -eq (Hash $planPath)) 'Replay/plan lineage mismatch'
Assert-True ($rp.prior_probe_sha256 -eq (Hash $probePath)) 'Capacity probe lineage mismatch'
Assert-True ($pr.script_sha256 -eq $files['d1_capacity_probe_v1.py']) 'Probe code mismatch'
Assert-True ($pr.plan_sha256 -eq (Hash $planPath)) 'Probe/plan lineage mismatch'
Assert-True ($r.historical_repo_provenance.commit -eq $historicalCommit) 'Historical commit mismatch'
Assert-True ($r.original_v3_stop_preserved -and ($r.original_eob_raw_convergence_verdict -eq 'FAIL_PRESERVED')) 'Historical failure record mismatch'
Assert-True ((-not $r.strain_access) -and (-not $r.o4c_access) -and (-not $r.lambda_fits) -and (-not $r.noise_simulations) -and (-not $r.scientific_execution_authorized)) 'Unexpected scientific scope'

$s = $r.summary
Assert-True (($s.events_completed -eq 44) -and ($s.planned_events -eq 44) -and
    ($s.timing_tests_completed -eq 308) -and ($s.timing_tests_planned -eq 308) -and
    ($s.original_residual_limits_met -eq 132) -and ($s.proposed_residual_limits_met -eq 308) -and
    ($s.proposed_delay_limits_met -eq 308) -and ($s.prefix_reconstruction_events_passed -eq 44) -and
    ($s.prefix_generation_attempts -eq 1408) -and ($s.reference_generations -eq 44)) 'Readiness counts differ from reviewed terminal output'
Assert-True ((@($r.events).Count -eq 44) -and (@($r.events.event | Sort-Object -Unique).Count -eq 44)) 'Event identity count mismatch'
$bad = @($r.events | Where-Object {
    -not $_.timing.proposed_engineering_limits_met -or -not $_.historical_prefix.bounded_reconstruction_pass -or
    -not $_.candidate_ledger_reconstructed -or -not $_.D_prefix_verified -or -not $_.exact_candidate_ids_disjoint
})
Assert-True ($bad.Count -eq 0) 'Individual event check failed'

# Capacity assessment is a record of already completed attempts, NOT permission to run.
function Get-RecordedTiming($data, [string]$family, [int]$expected, [int]$expectedValid) {
    $rows = @($data.attempts | Where-Object { $_.pool -like "*_$family" })
    Assert-True ($rows.Count -eq $expected) "Unexpected attempt count: $family"
    Assert-True (@($rows | Where-Object { $_.valid -eq $true }).Count -eq $expectedValid) "Unexpected valid count: $family"
    $times = @($rows | ForEach-Object {
        $t = [double]$_.seconds
        Assert-True (($t -gt 0) -and (-not [double]::IsInfinity($t)) -and (-not [double]::IsNaN($t))) "Invalid measured seconds: $family"
        $t
    } | Sort-Object)
    $m = $times | Measure-Object -Average -Sum
    [ordered]@{
        attempts = $expected
        valid = $expectedValid
        min_seconds = $times[0]
        mean_seconds = $m.Average
        p90_seconds_nearest_rank = $times[[int][math]::Ceiling(0.9 * $times.Count) - 1]
        max_seconds = $times[-1]
        sum_seconds = $m.Sum
    }
}
Assert-True (($pr.status -eq 'D1_CAPACITY_PROBE_COMPLETE_DESCRIPTIVE_ONLY') -and
    ($rp.status -eq 'D1_NYQUIST_REPLAY_COMPLETE_IMPL_REVIEW_REQUIRED')) 'Capacity report status differs'
Assert-True (($pr.attempted -eq 60) -and ($rp.attempted -eq 60) -and
    ($rp.recovered_previous_failures -eq 28) -and ($rp.previous_successes_unchanged -eq 32) -and
    ($rp.new_valid -eq 60) -and $rp.engineering_criteria_met) 'Capacity replay counts differ'
Assert-True ((@($pr.blockers).Count -eq 0) -and (@($rp.blockers).Count -eq 0)) 'Capacity report blockers present'
$ox = Get-RecordedTiming $pr 'XPHM' 12 12
$oe = Get-RecordedTiming $pr 'EOB' 48 20
$rx = Get-RecordedTiming $rp 'XPHM' 12 12
$re = Get-RecordedTiming $rp 'EOB' 48 48
Assert-True (($rx.p90_seconds_nearest_rank -eq 4.066) -and ($re.p90_seconds_nearest_rank -eq 21.029)) 'Replay timing differs from reviewed terminal output'
$estimateHours = 1.25 * 3520 * ($rx.p90_seconds_nearest_rank + $re.p90_seconds_nearest_rank) / 3600
Assert-True ($estimateHours -gt 24) 'Expected recorded capacity outcome differs'
$capacity = [ordered]@{
    status = 'D1A_CAPACITY_BLOCKED_24H'
    original_XPHM = $ox
    original_EOB = $oe
    replay_XPHM = $rx
    replay_EOB = $re
    successful_generation_only_estimate_hours = 1760 * ($rx.mean_seconds + $re.mean_seconds) / 3600
    full_attempt_cap_mean_estimate_hours = 3520 * ($rx.mean_seconds + $re.mean_seconds) / 3600
    generation_planning_estimate_hours = $estimateHours
    generation_cap_hours_proposed_v03 = 24
    margin_factor = 1.25
    planned_max_candidates = 7040
    planned_max_event_subspace_scans = 91520
    storage_and_scan_budget = 'NOT_VERIFIED'
    scope = 'Three historical events only; estimate is not a guaranteed bound or representative validation.'
    observed_host_free_bytes_at_review = [ordered]@{ C = 14110900224; D = 54619009024 }
    execution_authorized = $false
}

$gitTag = (Git-Checked rev-parse 'v3.0-stopped-0-edge^{commit}').Trim()
Assert-True ($gitTag -eq $historicalCommit) 'Historical Git tag changed'
Assert-True (@(Git-Checked status --porcelain).Count -eq 0) 'Repository is not clean. Preserve work and review git status.'

$base = (Git-Checked rev-parse HEAD).Trim()
$branch = 'o4c-d1-engineering'
$rel = 'scanner/gw/validation/o4c_d1_engineering'
$dest = Join-Path $Repo $rel
Assert-True (!(Test-Path -LiteralPath $dest)) 'Engineering record path already exists; preserve record'

$existing = & git -C $Repo show-ref --verify --quiet "refs/heads/$branch"
$rc = $LASTEXITCODE
Assert-True ($rc -eq 1) "Branch $branch already exists or could not be checked; preserve it"

$summary = [ordered]@{
    status = $r.status
    historical_tag = 'v3.0-stopped-0-edge'
    historical_commit = $historicalCommit
    repository_base = $base
    planned_branch = $branch
    readiness_report_sha256 = (Hash $report)
    readiness_report_bytes = (Get-Item -LiteralPath $report).Length
    pilot_draft_sha256 = (Hash $ReviewFile)
    addendum_draft_sha256 = (Hash $AddendumFile)
    record_script_sha256 = (Hash $PSCommandPath)
    capacity = $capacity
    plan_ledger_sha256_external = (Hash $planPath)
    phase_report_sha256 = (Hash $phasePath)
    convergence_report_sha256 = (Hash $convPath)
    replay_report_sha256 = (Hash $replayPath)
    capacity_probe_sha256 = (Hash $probePath)
    summary = $s
    scientific_execution_authorized = $false
    original_eob_raw_convergence_verdict = 'FAIL_PRESERVED'
    pilot_spec_status = 'V0.3_DRAFT_REVIEW_REQUIRED_CAPACITY_BLOCKED'
}
# Explicit source whitelist, plus an intentionally conservative local size cap.
$reportPaths = @($report,$phasePath,$convPath,$replayPath,$probePath)
foreach ($path in $reportPaths) {
    Assert-True ((Get-Item -LiteralPath $path).Length -le 10485760) "Audit report exceeds 10 MiB: $path"
}
$summary | ConvertTo-Json -Depth 12
if (!$CommitLocal) {
    Write-Host "RECORD_PRECHECK_PASS. No copies, branch or commit made. Use -CommitLocal for the local record." -ForegroundColor Green
    return
}

Git-Checked switch -c $branch
New-Item -ItemType Directory -Path "$dest/code" -ErrorAction Stop | Out-Null
New-Item -ItemType Directory -Path "$dest/audit" -ErrorAction Stop | Out-Null
foreach ($name in $files.Keys) {
    Copy-Item -LiteralPath (Join-Path $freeze $name) -Destination "$dest/code/$name" -ErrorAction Stop
}
Copy-Item -LiteralPath $ReviewFile -Destination "$dest/D1A_ENGINEERING_REVIEW_AND_PILOT_DRAFT_v0.3.md"
Copy-Item -LiteralPath $AddendumFile -Destination "$dest/O4c-1A_ADDENDUM_A1_v0.3_DRAFT.md"
Copy-Item -LiteralPath $PSCommandPath -Destination "$dest/code/record_d1a_engineering_v2.ps1"
foreach ($path in $reportPaths) {
    Copy-Item -LiteralPath $path -Destination "$dest/audit/$(Split-Path $path -Leaf)"
}
# Full candidate ledger remains in local audit storage; commit its exact hash only.
$utf8 = [System.Text.UTF8Encoding]::new($false)
$recordJson = $summary | ConvertTo-Json -Depth 12
[IO.File]::WriteAllText("$dest/audit/ENGINEERING_RECORD.json", ($recordJson.Replace([string][char]13 + [char]10,[string][char]10) + [char]10), $utf8)
$lines = @(Get-ChildItem -LiteralPath $dest -Recurse -File | Sort-Object FullName | ForEach-Object {
    $sub = $_.FullName.Substring($dest.Length + 1).Replace('\','/')
    "$(Hash $_.FullName)  $sub"
})
[IO.File]::WriteAllText("$dest/SHA256SUMS.txt", (($lines -join [char]10) + [char]10), $utf8)

# Stage only the exact expected path list. No data folders, wildcard adds or tag changes.
$expectedPaths = @(
    $files.Keys | ForEach-Object { "$rel/code/$_" }
)
$expectedPaths += "$rel/code/record_d1a_engineering_v2.ps1"
$expectedPaths += "$rel/D1A_ENGINEERING_REVIEW_AND_PILOT_DRAFT_v0.3.md"
$expectedPaths += "$rel/O4c-1A_ADDENDUM_A1_v0.3_DRAFT.md"
$expectedPaths += @($reportPaths | ForEach-Object { "$rel/audit/$(Split-Path $_ -Leaf)" })
$expectedPaths += "$rel/audit/ENGINEERING_RECORD.json"
$expectedPaths += "$rel/SHA256SUMS.txt"
$actualPaths = @(Get-ChildItem -LiteralPath $dest -Recurse -File | ForEach-Object {
    "$rel/" + $_.FullName.Substring($dest.Length + 1).Replace('\','/')
})
Assert-True (@(Compare-Object @($expectedPaths | Sort-Object) @($actualPaths | Sort-Object)).Count -eq 0) 'Unexpected archive contents'
Git-Checked add -- @expectedPaths
$staged = @(Git-Checked diff --cached --name-only)
Assert-True (@(Compare-Object @($expectedPaths | Sort-Object) @($staged | Sort-Object)).Count -eq 0) 'Unexpected staged contents' 
# Byte-for-byte check against the staged blobs (detect CRLF or filters).
foreach ($item in (Get-ChildItem -LiteralPath $dest -Recurse -File)) {
    $sub = $item.FullName.Substring($dest.Length + 1).Replace('\','/')
    $sourceBlob = (Git-Checked hash-object --no-filters -- $item.FullName).Trim()
    $stagedBlob = (Git-Checked rev-parse (":$rel/$sub")).Trim()
    Assert-True ($sourceBlob -eq $stagedBlob) "Staged bytes differ from archive: $sub"
}
Git-Checked diff --cached --stat
Git-Checked commit -m "O4c D1-A: record engineering evidence and 24-hour capacity block; pilot v0.3 draft"
Git-Checked log -1 --oneline
Assert-True ((Git-Checked rev-parse 'v3.0-stopped-0-edge^{commit}').Trim() -eq $historicalCommit) 'Historical tag changed'
Git-Checked status --short
Write-Host "LOCAL ENGINEERING RECORD COMMITTED. D1-A capacity blocked; no scientific execution or push. Historical tag retained." -ForegroundColor Green
