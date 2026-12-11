fn main() {
    // Builds `web/dist`, the output of `web/build.sh`, into the binary.
    wisp_webview::scheme::embed("../dist", "dist_files");
}
