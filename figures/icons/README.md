# Fish silhouettes

Silhouettes used in Figure 1 (drawn by `code/fig1.R`), obtained from [PhyloPic](https://www.phylopic.org). Both are in the public domain ([CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)).

| File | Species | Contributor | PhyloPic image |
|------|---------|-------------|----------------|
| `cod.svg` | *Gadus morhua* | Milton Tan | [bba1800a-dd86-451d-a79b-c5944cfe5231](https://www.phylopic.org/images/bba1800a-dd86-451d-a79b-c5944cfe5231) |
| `flounder.svg` | *Platichthys flesus* | Carlos Cano-Barbacil | [5e44dca8-d055-4f31-a6e1-4f4b3febdd8b](https://www.phylopic.org/images/5e44dca8-d055-4f31-a6e1-4f4b3febdd8b) |

The `.svg` files are the originals as downloaded. The `.png` files, which are what the R code reads, were rendered from them at 1200 pixels width with a transparent background:

```sh
inkscape cod.svg --export-type=png --export-filename=cod.png -w 1200
inkscape flounder.svg --export-type=png --export-filename=flounder.png -w 1200
```
