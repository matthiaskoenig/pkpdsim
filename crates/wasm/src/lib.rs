//! Import-free WebAssembly host. One instance per worker, one prepared model
//! per instance. The host owns both buffers. No caller-supplied pointer is read.
use pkpdsim_core::{MAX_BYTES, ModelTemplate, build_model, kp};
use std::cell::RefCell;

#[derive(Default)]
struct Host {
    input: Vec<u8>,
    output: String,
    model: Option<ModelTemplate>,
}

thread_local! {
    static HOST: RefCell<Host> = RefCell::default();
}

/// Reserve exactly len writable bytes until the next call. Zero means refused.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_input(len: usize) -> *mut u8 {
    HOST.with_borrow_mut(|host| {
        host.input.clear();
        host.output.clear();
        if len > MAX_BYTES || host.input.try_reserve(len).is_err() {
            return std::ptr::null_mut();
        }
        host.input.resize(len, 0);
        host.input.as_mut_ptr()
    })
}

fn execute(f: impl FnOnce(&str, &mut Option<ModelTemplate>) -> Result<String, String>) -> u32 {
    HOST.with_borrow_mut(|host| {
        let result = std::str::from_utf8(&host.input)
            .map_err(|_| "input is not UTF-8".to_owned())
            .and_then(|input| f(input, &mut host.model));
        let status = u32::from(result.is_err());
        host.output = result.unwrap_or_else(|message| message);
        status
    })
}

/// Transform UTF-8 comp SBML to flat SBML.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_build() -> u32 {
    execute(|xml, _| build_model(xml).map_err(|e| e.to_string()))
}

/// Prepare a template and return its editable parameter ids as JSON.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_prepare() -> u32 {
    execute(|xml, slot| {
        let model = ModelTemplate::new(xml).map_err(|e| e.to_string())?;
        let ids = serde_json::to_string(&model.parameters().collect::<Vec<_>>())
            .map_err(|e| e.to_string())?;
        *slot = Some(model);
        Ok(ids)
    })
}

/// Apply a JSON object of initial parameter values to the current template.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_render() -> u32 {
    execute(|json, slot| {
        let model = slot.as_ref().ok_or("no model prepared")?;
        if json.len() > 1024 * 1024 {
            return Err("overrides exceed 1 MiB".into());
        }
        let values = serde_json::from_str(json).map_err(|e| e.to_string())?;
        model.render(&values).map_err(|e| e.to_string())
    })
}

/// Compute a batch of tissue coefficients, JSON in and out.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_rodgers_rowland() -> u32 {
    execute(|json, _| kp::rodgers_rowland_json(json).map_err(|e| e.to_string()))
}

/// Compute modified Poulin and Theil partition coefficients in tissue order.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_berezhkovskiy() -> u32 {
    execute(|json, _| kp::berezhkovskiy_json(json).map_err(|e| e.to_string()))
}

/// Address of the UTF-8 result or error message until the next call.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_output_ptr() -> *const u8 {
    HOST.with_borrow(|host| host.output.as_ptr())
}

/// Length in bytes of the UTF-8 result or error message.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_output_len() -> usize {
    HOST.with_borrow(|host| host.output.len())
}

/// Normalize, couple or query a portable PBPK definition.
#[unsafe(no_mangle)]
pub extern "C" fn pkpdsim_definition() -> u32 {
    execute(|json, _| pkpdsim_core::definition::json::execute(json))
}
