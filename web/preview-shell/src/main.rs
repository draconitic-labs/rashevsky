//! Serves `web/dist` in a WebKitGTK window, through wisp and its wisp-webview add-on, so the demo is
//! tested in the webview it targets.
use wisp::prelude::*;
use wisp_webview::{Event, Webview, WebviewOptions, same_origin, scheme};

const DIST: scheme::Files = include!(concat!(env!("OUT_DIR"), "/dist_files.rs"));
/// What `web/README.md` asks a site to serve the demo with.
const CSP: &str = "default-src 'self'; script-src 'self' 'wasm-unsafe-eval'; style-src 'self'; img-src 'self' data:; font-src 'self'; connect-src 'self'";
const APP_ID: &str = "rashevsky-web-preview";

struct Preview {
    web: Option<Webview>,
}

impl App for Preview {
    type Message = Event;

    fn init(&mut self, cx: &mut Ctx<Event>) {
        let options = WebviewOptions::new("Rashevsky demo preview", scheme::url(APP_ID, "/"))
            .size(1280.0, 800.0)
            .background([0x14, 0x17, 0x1a, 0xff])
            .app_id(APP_ID)
            .incognito(true)
            .scheme(APP_ID, scheme::serve(DIST, Some(CSP)));
        let origin = scheme::origin(APP_ID);
        match Webview::open(options, move |url: &str| same_origin(url, &origin), cx.proxy(), |event| event) {
            Ok(web) => self.web = Some(web),
            Err(e) => {
                eprintln!("the window failed to open: {e}");
                cx.quit();
            }
        }
    }

    /// The webview is the only window.
    fn view(&self, _window: WindowId) -> Element<Event> {
        text("").into()
    }

    fn update(&mut self, event: Event, cx: &mut Ctx<Event>) {
        match event {
            Event::CloseRequested => {
                if let Some(web) = &mut self.web {
                    web.close();
                }
            }
            Event::Closed => cx.quit(),
            Event::Failed(why) => eprintln!("the web engine: {why}"),
            _ => {}
        }
    }
}

fn main() {
    for (key, value) in
        [("WEBKIT_DISABLE_DMABUF_RENDERER", "1"), ("GDK_BACKEND", "x11"), ("WEBKIT_DISABLE_COMPOSITING_MODE", "1")]
    {
        if std::env::var_os(key).is_none() {
            // SAFETY: nothing else runs yet.
            unsafe { std::env::set_var(key, value) };
        }
    }
    if let Err(e) = wisp::run_until_quit(Preview { web: None }) {
        eprintln!("the window failed to open: {e}");
        std::process::exit(1);
    }
}
