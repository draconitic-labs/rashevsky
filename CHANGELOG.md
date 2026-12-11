# Changelog

## Unreleased

- The desktop workbench and the demo's preview window run on [wisp](https://github.com/draconitic-labs/wisp) and its wisp-webview add-on instead of Tauri. The packaged binary goes from 24 MB to 14 MB, and the license notices shrink from about 425 KB to 165 KB. The rpm and deb keep the 0.1.0 layout; they are now built by `desktop/scripts/package.sh`. Opening and saving files go through the desktop's file-chooser portal.

## 0.1.0

First release: the engine, its command line, Python bindings, desktop workbench and WebAssembly demo. Before it, three rounds of fresh-context review of the numerics reported 77 groups of defects, each now a regression test in `crates/rashevsky/tests`. Three more cold reviews of the move to the bundled iCH360 model reported 50 findings, the last round none of high severity; each one that held up was fixed.
