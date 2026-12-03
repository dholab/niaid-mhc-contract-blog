# Non-human Primate MHC and KIR Allele Discovery and Typing Technology Development

Methods notes and data from the Dave O'Connor lab (https://dho.pathology.wisc.edu), University of Wisconsin–Madison, under NIAID
contract 75N93021C00006.

**Site:** https://dholab.github.io/niaid-mhc-contract-blog/

## Writing a post

1. Install [Quarto](https://quarto.org/docs/get-started/).
2. Create a folder `posts/YYYY-MM-DD-short-title/` with an `index.qmd` (copy an existing post).
3. Preview locally: `quarto preview`
4. If the post runs code, render it locally (`quarto render`) and commit the `_freeze/` folder
   along with the post. CI publishes frozen results and does not re-run analyses.
5. Remove `draft: true` from the post's header when it is ready, then push to `main`.
   GitHub Actions publishes the site.
