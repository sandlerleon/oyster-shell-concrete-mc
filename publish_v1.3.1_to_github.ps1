# Push release v1.3.1 (revision R1 for Cambridge Materials: Circularity) to GitHub.
# Run in PowerShell; requires git and the GitHub CLI `gh`, logged in as sandlerleon.
$repoDir = "C:\Users\Leon\Downloads\Oyster_work\repo_p1"
$slug    = "sandlerleon/oyster-shell-concrete-mc"
Set-Location $repoDir

function Check($what) { if ($LASTEXITCODE -ne 0) { Write-Host "FAILED: $what" -ForegroundColor Red; exit 1 } }

git push origin main; Check "git push main"
git push origin v1.3.1; Check "git push tag v1.3.1"

gh release create v1.3.1 `
    "manuscript\cambridge_R1\Oyster_P1_CMC_Manuscript_R1.pdf" `
    "manuscript\cambridge_R1\Supplementary_Material_S1_R1.pdf" `
    --repo $slug --title "v1.3.1" `
    --notes "Revision R1 for Cambridge Materials: Circularity (CMO-2026-0020), final: adds the multi-study experimental benchmark dataset (benchmark_data/shell_strength_benchmark.csv, 14 published mixes with source location and basis of every value) and the final revised manuscript, in which the seven performance statements are framed as author-defined candidate hypotheses. No result file changed."
Check "gh release create"

Write-Host "Done: https://github.com/$slug/releases/tag/v1.3.1" -ForegroundColor Green
