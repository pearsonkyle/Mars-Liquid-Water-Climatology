# Security

Please report a vulnerability privately through GitHub: the repository's **Security** tab, then
**Report a vulnerability**. Do not open a public issue for it.

In scope: the Python package in `src/`, the scripts in `scripts/` and the workflows in `.github/workflows/`.
The package runs locally, needs no credentials and sends nothing anywhere. The only network access is
downloading public data (the Laskar 2004 solution from IMCCE and the USGS elevation model) when a script
is first run.
