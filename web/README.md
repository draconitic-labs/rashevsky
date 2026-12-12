# Rashevsky browser demo

The [live demo](https://draconitic-labs.github.io/rashevsky/) displays the bundled iCH360 map. A Rust solver compiled to WebAssembly runs in the page. The [main README](../README.md) covers the full engine and its numerical limits.

## Build the static files

Run the commands below from the repository root. Install the `wasm32-unknown-unknown` Rust target and match `wasm-bindgen-cli` to the exact `wasm-bindgen` version in [the WebAssembly manifest](../crates/rashevsky-wasm/Cargo.toml).

```sh
./web/build.sh
```

Serve `web/dist/` as static files. The site's Content Security Policy must allow `script-src 'self' 'wasm-unsafe-eval'` so the page can load the WebAssembly module.

## Check the embedded view

Build the static files first. The preview shell embeds `web/dist/` at compile time, so rebuild the shell after each change.

```sh
(cd web/preview-shell && cargo build --release --locked)
```

Run `rashevsky-web-preview` from the release output directory to check the target webview. [The desktop driver](../desktop/scripts/drive.py) can also run the preview.

## Keep the notices with the demo

Deploy the whole output directory. The page links to `NOTICE-iCH360.txt` and `THIRD-PARTY-NOTICES.txt`, which the build copies alongside `LICENSE.txt`. Keep the font licence in `fonts/` as well.

Before commercial use, read the [data notes on iCH360 and BiGG](../docs/DATA.md#ich360-and-bigg).
