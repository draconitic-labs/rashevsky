fn main() {
    // Builds `desktop/ui` into the binary, for the page's scheme.
    wisp_webview::scheme::embed("../ui", "ui_files");
}
