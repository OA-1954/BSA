# Security policy

This repository holds a static, client-side model and an accompanying web
page. It collects no data, has no backend, no accounts, and no secrets.

## What is protected, and how

- **Transport:** when published with GitHub Pages, the site is served only
  over HTTPS/TLS (`https://<user>.github.io/...`); GitHub issues and renews
  the certificate automatically. In the repository's Settings → Pages,
  leave **Enforce HTTPS** checked (it is on by default for `github.io`).
- **Content Security Policy:** `index.html` ships a strict CSP
  (`default-src 'none'`, same-origin only for script/style/images/fonts,
  `connect-src 'none'`) so the page cannot load or send data to any other
  origin, even if its markup were later tampered with.
- **No data to encrypt at rest:** the page makes no network requests, sets
  no cookies, and does not use `localStorage` or `sessionStorage`. Nothing
  a user enters (pH, perfusion radius, etc.) ever leaves their browser.
- **Dependency security:** `.github/dependabot.yml` opens a pull request
  automatically whenever a known vulnerability is published for NumPy,
  SciPy, Matplotlib, or any GitHub Action this repo uses.
- **Reproducibility check:** `.github/workflows/tests.yml` runs the test
  suite and regenerates `results.json` and the figures on every push, and
  fails if the output no longer matches what is committed — so a silent
  change to the model would be caught, not merged quietly.

## Reporting a problem

If you find a security issue (for example, a CSP bypass, or a dependency
with a known vulnerability not yet caught by Dependabot), please open a
private report via GitHub's "Report a vulnerability" button under this
repository's Security tab, rather than a public issue.

## Not covered

This is a research-illustration tool, not a medical device, and is not
validated for clinical use. "Secure" here means the code and page are
hardened against tampering and data exposure — it does not mean the model
itself has been clinically validated. See the manuscript and README for
the model's assumptions and limits.
