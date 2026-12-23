# Pushing this to GitHub

The repository is already built: eleven commits, in the order that shows the
thresholds were fixed before the held-out complexes were scored. Nothing
needs committing. You only need to publish it.

## 1. Set your identity on the existing commits

They were authored as "Krishiv Chinta <krishiv@example.com>". Replace the
address with the one on your GitHub account:

```bash
cd af-confidence-benchmark
git config user.email "you@example.com"
git config user.name "Krishiv Chinta"
git rebase -r --root --exec 'git commit --amend --no-edit --reset-author'
```

The rebase rewrites every commit with the new author, keeping the order,
the messages and the dates of authorship intact.

## 2. Create the repository and push

On github.com, make a new empty repository — no README, no .gitignore, no
licence, since this already has all three. Then:

```bash
git remote add origin https://github.com/<your-username>/<repo-name>.git
git push -u origin main
```

If you have the GitHub CLI signed in, both steps at once:

```bash
gh repo create <repo-name> --public --source=. --push
```

## 3. Fill the two placeholders

`paper/methods.md` and `paper/references.md` contain `<repository URL>` and
`<Zenodo DOI>`. Fill the first once the repository is up. The second waits
until you deposit the raw AlphaFold archives on Zenodo, which also gives
the data a citable identifier and a timestamp you do not control.

## 4. Add the missing job files

`jobs/` holds the fitting batches and held-out part 3. Parts 1, 2, 4 and 5
are in your Downloads and should go in the same folder:

```bash
cp /mnt/c/Users/krisc/Downloads/bench2_part1.json jobs/holdout_part1.json
cp /mnt/c/Users/krisc/Downloads/bench2_part2.json jobs/holdout_part2.json
cp /mnt/c/Users/krisc/Downloads/bench2_part4.json jobs/holdout_part4.json
cp /mnt/c/Users/krisc/Downloads/bench2_part5.json jobs/holdout_part5.json
git add jobs/
git commit -m "Remaining held-out job definitions"
```

## A note on what the history proves

Commit dates can be rewritten, so the ordering is evidence rather than
proof. It is the standard reviewers accept. A Zenodo deposit carries a
timestamp you cannot alter, which is why step 3 is worth doing before
submission rather than after.
