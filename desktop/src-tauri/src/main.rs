//! Desktop workbench of the Rashevsky engine. The window shows `desktop/ui` through wisp and its
//! wisp-webview add-on; this process holds the open models and runs the analyses on background threads.
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod commands;
mod jobs;
mod payload;

use commands::AppState;
use serde::Serialize;
use serde::de::DeserializeOwned;
use serde_json::Value;
use std::sync::Arc;
use wisp::desktop::FileDialog;
use wisp::prelude::*;
use wisp_webview::{Event, Invoke, Webview, WebviewOptions, same_origin, scheme};

/// The interface, built in by build.rs.
const UI: scheme::Files = include!(concat!(env!("OUT_DIR"), "/ui_files.rs"));
const CSP: &str = "default-src 'self'; script-src 'self'; style-src 'self'; img-src 'self' data:; font-src 'self'; connect-src 'none'; object-src 'none'; frame-src 'none'; base-uri 'none'; form-action 'none'";
/// The program name, which the launcher's `StartupWMClass` matches, and the page's scheme.
const APP_ID: &str = "rashevsky-desktop";

/// One argument of a call, by the name the page gives it. A missing one reads as null, so an
/// optional argument can be left out.
fn arg<T: DeserializeOwned>(args: &Value, name: &str) -> Result<T, String> {
    serde_json::from_value(args.get(name).cloned().unwrap_or(Value::Null)).map_err(|e| format!("argument {name}: {e}"))
}

fn answer<T: Serialize>(reply: Result<T, String>) -> Result<Value, String> {
    reply.and_then(|v| serde_json::to_value(v).map_err(|e| e.to_string()))
}

/// The system's file dialog, for the file the page opens or the path it saves to.
fn pick(args: &Value, save: bool) -> Result<Option<String>, String> {
    let title: String = arg(args, "title")?;
    let filter: String = arg(args, "filter")?;
    let globs: Vec<String> = arg::<Vec<String>>(args, "extensions")?.iter().map(|e| format!("*.{e}")).collect();
    let globs: Vec<&str> = globs.iter().map(String::as_str).collect();
    let mut dialog = FileDialog::new().title(title).filter(filter, &globs);
    let path = if save {
        if let Some(name) = arg::<Option<String>>(args, "name")? {
            dialog = dialog.file_name(name);
        }
        dialog.save()
    } else {
        dialog.open().map(|paths| paths.into_iter().next())
    };
    match path.map_err(|e| e.to_string())? {
        Some(path) => path.into_os_string().into_string().map(Some).map_err(|_| "that file's name is not UTF-8".into()),
        None => Ok(None),
    }
}

/// Runs one call from the page.
fn call(state: &AppState, command: &str, args: &str) -> Result<Value, String> {
    use commands as c;
    let a: Value = serde_json::from_str(args).map_err(|e| e.to_string())?;
    let a = &a;
    match command {
        "startup" => Ok(c::startup()),
        "bundled_terms" => answer(Ok(c::bundled_terms())),
        "open_bundled" => answer(c::open_bundled(state, arg(a, "name")?)),
        "open_file" => answer(c::open_file(state, arg(a, "path")?)),
        "download_model" => answer(c::download_model(arg(a, "name")?)),
        "solve" => answer(c::solve(state, arg(a, "request")?)),
        "reaction_range" => {
            answer(c::reaction_range(state, arg(a, "id")?, arg(a, "fraction")?, arg(a, "perturbation")?))
        }
        "layout" => {
            answer(c::layout(state, arg(a, "curated")?, arg(a, "subsystem")?, arg(a, "fluxes")?, arg(a, "count")?))
        }
        "start_screen" => answer(c::start_screen(state, arg(a, "request")?)),
        "start_sampling" => answer(c::start_sampling(state, arg(a, "request")?)),
        "poll_job" => answer(c::poll_job(state, arg(a, "id")?)),
        "cancel_job" => {
            c::cancel_job(state, arg(a, "id")?);
            Ok(Value::Null)
        }
        "envelope" => answer(c::envelope(
            state,
            arg(a, "control")?,
            arg(a, "target")?,
            arg(a, "points")?,
            arg(a, "perturbation")?,
        )),
        "variability" => answer(c::variability(state, arg(a, "fraction")?, arg(a, "perturbation")?)),
        "kinetic_open" => answer(c::kinetic_open(state, arg(a, "path")?)),
        "kinetic_simulate" => answer(c::kinetic_simulate(
            state,
            arg(a, "end")?,
            arg(a, "steps")?,
            arg(a, "method")?,
            arg(a, "overrides")?,
        )),
        "kinetic_control" => answer(c::kinetic_control(state, arg(a, "overrides")?)),
        "kinetic_stochastic" => answer(c::kinetic_stochastic(
            state,
            arg(a, "end")?,
            arg(a, "steps")?,
            arg(a, "runs")?,
            arg(a, "seed")?,
            arg(a, "epsilon")?,
            arg(a, "overrides")?,
        )),
        "atlas" => answer(c::atlas(state, arg(a, "perturbation")?)),
        "export_fluxes" => answer(c::export_fluxes(state, arg(a, "path")?, arg(a, "fluxes")?)),
        "export_escher" => answer(c::export_escher(state, arg(a, "path")?, arg(a, "fluxes")?, arg(a, "subsystem")?)),
        "export_sbml" => answer(c::export_sbml(arg(a, "input")?, arg(a, "output")?)),
        "validation" => c::validation(),
        "qa_log" => {
            c::qa_log(arg(a, "line")?);
            Ok(Value::Null)
        }
        "pick_file" => answer(pick(a, false)),
        "pick_save" => answer(pick(a, true)),
        other => Err(format!("no command named {other}")),
    }
}

#[derive(Clone)]
enum Msg {
    Web(Event),
    Answered(u64, Result<Value, String>),
}

struct Workbench {
    state: Arc<AppState>,
    web: Option<Webview>,
}

impl App for Workbench {
    type Message = Msg;

    fn init(&mut self, cx: &mut Ctx<Msg>) {
        let options = WebviewOptions::new("Rashevsky", scheme::url(APP_ID, "/"))
            .size(1560.0, 980.0)
            .min_size(1080.0, 680.0)
            .background([0x14, 0x17, 0x1a, 0xff])
            .app_id(APP_ID)
            .incognito(true)
            .scheme(APP_ID, scheme::serve(UI, Some(CSP)));
        let origin = scheme::origin(APP_ID);
        let allow = move |url: &str| same_origin(url, &origin);
        match Webview::open(options, allow, cx.proxy(), Msg::Web) {
            Ok(web) => self.web = Some(web),
            Err(e) => {
                eprintln!("the window failed to open: {e}");
                cx.quit();
            }
        }
    }

    /// The webview is the only window.
    fn view(&self, _window: WindowId) -> Element<Msg> {
        text("").into()
    }

    fn update(&mut self, msg: Msg, cx: &mut Ctx<Msg>) {
        match msg {
            // Each call runs on its own thread, as Tauri's async commands did.
            Msg::Web(Event::Invoke(Invoke { id, command, args, .. })) => {
                let state = self.state.clone();
                cx.spawn(move || Msg::Answered(id, call(&state, &command, &args)));
            }
            Msg::Web(Event::CloseRequested) => {
                if let Some(web) = &mut self.web {
                    web.close();
                }
            }
            Msg::Web(Event::Closed) => cx.quit(),
            Msg::Web(Event::Failed(why)) => eprintln!("the web engine: {why}"),
            Msg::Web(_) => {}
            Msg::Answered(id, reply) => {
                let Some(web) = &self.web else { return };
                match reply {
                    Ok(value) => web.resolve(id, &value.to_string()),
                    Err(message) => web.reject(id, &Value::String(message).to_string()),
                }
            }
        }
    }
}

fn main() {
    // This machine's WebKitGTK crashes on Wayland with its DMA-BUF renderer ("Error 71"), and the
    // same flags keep software canvases smooth elsewhere. Anything set by the caller wins.
    #[cfg(target_os = "linux")]
    for (key, value) in
        [("WEBKIT_DISABLE_DMABUF_RENDERER", "1"), ("GDK_BACKEND", "x11"), ("WEBKIT_DISABLE_COMPOSITING_MODE", "1")]
    {
        if std::env::var_os(key).is_none() {
            // SAFETY: nothing else runs yet, so no thread can read the environment concurrently.
            unsafe { std::env::set_var(key, value) };
        }
    }
    let _ = rayon::ThreadPoolBuilder::new().stack_size(64 << 20).build_global();
    let app = Workbench { state: Arc::new(AppState::default()), web: None };
    if let Err(e) = wisp::run_until_quit(app) {
        eprintln!("the window failed to open: {e}");
        std::process::exit(1);
    }
}
