# Push release v1.3.0 (revision R1 for Cambridge Materials: Circularity) to GitHub.
# Run in PowerShell; requires git and the GitHub CLI `gh`, logged in as sandlerleon.
$repoDir = "C:\Users\Leon\Downloads\Oyster_work\repo_p1"
$slug    = "sandlerleon/oyster-shell-concrete-mc"
Set-Location $repoDir

function Check($what) { if ($LASTEXITCODE -ne 0) { Write-Host "FAILED: $what" -ForegroundColor Red; exit 1 } }

git push origin main; Check "git push main"
git push origin v1.3.0; Check "git push tag v1.3.0"

gh release create v1.3.0 `
    "manuscript\cambridge_R1\Oyster_P1_CMC_Manuscript_R1.pdf" `
    "manuscript\cambridge_R1\Supplementary_Material_S1_R1.pdf" `
    --repo $slug --title "v1.3.0" `
    --notes "Revision R1 for Cambridge Materials: Circularity (CMO-2026-0020): break-even shell haul distance, restricted mean service life and censoring at the 100-year horizon, Sobol analysis of the strength-matched carbon change, Supplementary Figure S1, and the revised manuscript. No earlier result file changed."
Check "gh release create"

Write-Host "Done: https://github.com/$slug/releases/tag/v1.3.0" -ForegroundColor Green
