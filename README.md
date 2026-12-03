# NIAID MHC Contract Blog

Methods notes and data on macaque MHC genotyping from the DHO lab.

**Site:** https://dholab.github.io/niaid-mhc-contract-blog/

## Writing a post

1. Install [Quarto](https://quarto.org/docs/get-started/).
2. Create a folder `posts/YYYY-MM-DD-short-title/` with an `index.qmd` (copy an existing post).
3. Preview locally: `quarto preview`
4. If the post runs code, render it locally (`quarto render`) and commit the `_freeze/` folder
   along with the post. CI publishes frozen results and does not re-run analyses.
5. Remove `draft: true` from the post's header when it is ready, then push to `main`.
   GitHub Actions publishes the site.
