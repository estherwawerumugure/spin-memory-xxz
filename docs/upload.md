# Uploading the large state bank from macOS

Extract the ZIP and publish its contents. Keep the ZIP itself outside the repository. Each compressed state file is about one megabyte. The example below separates the upload into smaller pushes for intermittent connections. It uses a new empty repository named spin-memory-xxz and expects SSH access already configured for the correct account.

## Prepare the repository

Create an empty repository with no README, license or initial commit. Download the archive to Downloads. Replace YOUR_USERNAME and YOUR_KEY below before running these commands. Verify the owner of the remote. Use your own Git author name and verified email.

~~~bash
cd ~/Downloads
git clone --config core.sshCommand="ssh -i ~/.ssh/YOUR_KEY -o IdentitiesOnly=yes" git@github.com:YOUR_USERNAME/spin-memory-xxz.git
cd spin-memory-xxz
git remote -v
git status
~~~

Only proceed in the new empty clone. If your Git identity is unset, configure user.name and user.email locally in this folder. Then extract and verify the archive.

~~~bash
unzip ../Esther_Spin_Memory.zip
python3 manifest.py results --check
git status --short
~~~

Review the files and README. The project contains AI-assisted code and results. Retain the disclosure and distinguish any independent extensions. The next block publishes the source and summaries, then two seeds at a time, then the tests workflow. Intermediate commits are partial uploads. The complete data audit is expected to work after the final batch.

## Upload or resume

From the extracted clone on the main branch, run

~~~bash
(
set -e
test "$(git branch --show-current)" = main
test -f results/SHA256SUMS
test -f spinmemory/chain.py
python3 manifest.py results --check
if git rev-parse --verify HEAD >/dev/null 2>&1
then
    git push -u origin main
fi
send_batch () {
    git add -- "$@"
    if ! git diff --cached --quiet
    then
        git commit -m "Add $batch"
        git push -u origin main
    fi
}
batch="spin-chain solver, report and numerical summaries"
send_batch .gitignore README.md requirements.txt *.py docs spinmemory tests results/*.csv results/*.pdf results/*.png results/SHA256SUMS
for s in 100 102 104 106 108 110 112 114 116 118 120 122
do
    next=$((s+1))
    batch="wavefunction histories for seeds $s and $next"
    send_batch results/states/s${s}_*.npz results/states/s${next}_*.npz
done
batch="continuous integration for the complete archive"
send_batch .github
git status --short
)
~~~

After a network interruption, return to that same clone and rerun only the upload block. Its first push sends any pending local commit. The remaining steps skip unchanged batches. Use this block only for the initial unmodified upload. Do not force push. If another person updates the remote, inspect their changes first. The project has no dependency on a particular GitHub account.
