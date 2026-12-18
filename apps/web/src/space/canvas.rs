//! The WebGL2 drawing of the chemical-space view: one vertex per structure, the branches as lines between vertices and the structures as points on top.

use js_sys::Array;
use wasm_bindgen::{JsCast as _, JsValue};
use web_sys::{
    HtmlCanvasElement, WebGl2RenderingContext as Gl, WebGlBuffer, WebGlProgram, WebGlShader,
    WebGlUniformLocation, WebGlVertexArrayObject,
};

use super::geometry::Point;

const POSITION: u32 = 0;
const COLOUR: u32 = 1;
/// Opacity of a branch relative to the structures it joins.
const BRANCH_OPACITY: f64 = 0.35;

/// Places a vertex and passes its colour on. The less opaque a vertex, the further back it lies, so the structures of the selection cover the pale ones and one pale point hides the pale points behind it.
const VERTEX_SHADER: &str = "#version 300 es
in vec2 position;
in vec4 colour;
uniform vec4 view;
uniform vec4 style;
out vec4 tint;
void main() {
    gl_Position = vec4(position * view.xy + view.zw, 1.0 - colour.a, 1.0);
    gl_PointSize = style.x;
    tint = colour;
}";

/// Colours a pixel of a branch, or of a structure when it lies inside the disc of its point.
const FRAGMENT_SHADER: &str = "#version 300 es
precision highp float;
in vec4 tint;
uniform vec4 style;
out vec4 colour;
void main() {
    if (style.z > 0.5 && distance(gl_PointCoord, vec2(0.5)) > 0.5) {
        discard;
    }
    colour = vec4(tint.rgb, tint.a * style.y);
}";

/// Reasons the view cannot be drawn.
#[derive(Debug, thiserror::Error)]
pub(crate) enum CanvasError {
    #[error("this browser gives no WebGL2 context")]
    NoContext,
    #[error("the graphics card refused a shader, {0}")]
    Shader(String),
    #[error("the graphics card refused a buffer")]
    Buffer,
    #[error("the layout holds more structures or branches than one drawing call takes")]
    TooLarge,
}

/// The graphics context of a canvas with the layout uploaded to it.
pub(crate) struct Canvas {
    element: HtmlCanvasElement,
    context: Gl,
    vertices: WebGlVertexArrayObject,
    colours: WebGlBuffer,
    view: WebGlUniformLocation,
    style: WebGlUniformLocation,
    structure_count: i32,
    branch_ends: i32,
}

impl Canvas {
    /// Uploads the layout to the graphics context of `element`.
    ///
    /// `positions` holds two little-endian `f32` per structure, `branches` two little-endian `u32` structure indices per branch and `colours` four bytes per structure.
    ///
    /// # Errors
    ///
    /// Returns a [`CanvasError`] when the browser gives no WebGL2 context or the graphics card refuses the program or a buffer.
    pub(crate) fn new(
        element: &HtmlCanvasElement,
        positions: &[u8],
        branches: &[u8],
        colours: &[u8],
    ) -> Result<Self, CanvasError> {
        let context: Gl = element
            .get_context("webgl2")
            .ok()
            .flatten()
            .and_then(|context| context.dyn_into().ok())
            .ok_or(CanvasError::NoContext)?;
        let program = link(&context)?;
        context.use_program(Some(&program));
        let uniform = |name| {
            context
                .get_uniform_location(&program, name)
                .ok_or_else(|| CanvasError::Shader(format!("`{name}` is missing")))
        };
        let view = uniform("view")?;
        let style = uniform("style")?;
        let vertices = context.create_vertex_array().ok_or(CanvasError::Buffer)?;
        context.bind_vertex_array(Some(&vertices));
        upload(&context, Gl::ARRAY_BUFFER, positions, Gl::STATIC_DRAW)?;
        context.enable_vertex_attrib_array(POSITION);
        context.vertex_attrib_pointer_with_i32(POSITION, 2, Gl::FLOAT, false, 0, 0);
        let colour_buffer = upload(&context, Gl::ARRAY_BUFFER, colours, Gl::DYNAMIC_DRAW)?;
        context.enable_vertex_attrib_array(COLOUR);
        context.vertex_attrib_pointer_with_i32(COLOUR, 4, Gl::UNSIGNED_BYTE, true, 0, 0);
        upload(
            &context,
            Gl::ELEMENT_ARRAY_BUFFER,
            branches,
            Gl::STATIC_DRAW,
        )?;
        context.enable(Gl::BLEND);
        context.blend_func_separate(
            Gl::SRC_ALPHA,
            Gl::ONE_MINUS_SRC_ALPHA,
            Gl::ONE,
            Gl::ONE_MINUS_SRC_ALPHA,
        );
        context.clear_color(0.0, 0.0, 0.0, 0.0);
        Ok(Self {
            element: element.clone(),
            context,
            vertices,
            colours: colour_buffer,
            view,
            style,
            structure_count: i32::try_from(positions.len() / 8)
                .map_err(|_| CanvasError::TooLarge)?,
            branch_ends: i32::try_from(branches.len() / 4).map_err(|_| CanvasError::TooLarge)?,
        })
    }

    /// Replaces the colour of every structure by `colours`, four bytes per structure.
    pub(crate) fn recolour(&self, colours: &[u8]) {
        self.context
            .bind_buffer(Gl::ARRAY_BUFFER, Some(&self.colours));
        self.context
            .buffer_sub_data_with_i32_and_u8_array(Gl::ARRAY_BUFFER, 0, colours);
    }

    /// Gives the drawing as many pixels as a canvas of `size` layout pixels has on a screen of `ratio` device pixels per layout pixel.
    pub(crate) fn resize(&self, size: Point, ratio: f64) {
        for (attribute, length) in [("width", size[0]), ("height", size[1])] {
            // A canvas that refuses the attribute keeps its size and the drawing stays whole, only coarser.
            let _ = self
                .element
                .set_attribute(attribute, &format!("{:.0}", (length * ratio).max(1.0)));
        }
        let pixels = |length: u32| i32::try_from(length).unwrap_or(i32::MAX);
        self.context.viewport(
            0,
            0,
            pixels(self.element.width()),
            pixels(self.element.height()),
        );
    }

    /// Draws the branches and then the structures, a layout point going to clip space through `clip`, each structure `point_size` device pixels wide.
    pub(crate) fn draw(&self, clip: [f64; 4], point_size: f64) {
        let context = &self.context;
        context.clear(Gl::COLOR_BUFFER_BIT | Gl::DEPTH_BUFFER_BIT);
        context.bind_vertex_array(Some(&self.vertices));
        context.uniform4fv_with_f32_sequence(Some(&self.view), &sequence(clip));
        context.disable(Gl::DEPTH_TEST);
        context.uniform4fv_with_f32_sequence(
            Some(&self.style),
            &sequence([1.0, BRANCH_OPACITY, 0.0, 0.0]),
        );
        context.draw_elements_with_i32(Gl::LINES, self.branch_ends, Gl::UNSIGNED_INT, 0);
        context.enable(Gl::DEPTH_TEST);
        context.uniform4fv_with_f32_sequence(
            Some(&self.style),
            &sequence([point_size, 1.0, 1.0, 0.0]),
        );
        context.draw_arrays(Gl::POINTS, 0, self.structure_count);
    }
}

/// Four numbers as the JavaScript sequence a uniform is set from.
fn sequence(values: [f64; 4]) -> JsValue {
    values
        .into_iter()
        .map(JsValue::from_f64)
        .collect::<Array>()
        .into()
}

/// Creates a buffer bound to `target` that holds `bytes`.
fn upload(context: &Gl, target: u32, bytes: &[u8], usage: u32) -> Result<WebGlBuffer, CanvasError> {
    let buffer = context.create_buffer().ok_or(CanvasError::Buffer)?;
    context.bind_buffer(target, Some(&buffer));
    context.buffer_data_with_u8_array(target, bytes, usage);
    Ok(buffer)
}

/// Compiles one shader of the program.
fn compile(context: &Gl, kind: u32, source: &str) -> Result<WebGlShader, CanvasError> {
    let refused = || CanvasError::Shader("no shader could be created".to_owned());
    let shader = context.create_shader(kind).ok_or_else(refused)?;
    context.shader_source(&shader, source);
    context.compile_shader(&shader);
    if context
        .get_shader_parameter(&shader, Gl::COMPILE_STATUS)
        .is_truthy()
    {
        Ok(shader)
    } else {
        Err(CanvasError::Shader(
            context.get_shader_info_log(&shader).unwrap_or_default(),
        ))
    }
}

/// Compiles and links the program that draws branches and structures.
fn link(context: &Gl) -> Result<WebGlProgram, CanvasError> {
    let program = context
        .create_program()
        .ok_or_else(|| CanvasError::Shader("no program could be created".to_owned()))?;
    context.attach_shader(
        &program,
        &compile(context, Gl::VERTEX_SHADER, VERTEX_SHADER)?,
    );
    context.attach_shader(
        &program,
        &compile(context, Gl::FRAGMENT_SHADER, FRAGMENT_SHADER)?,
    );
    context.bind_attrib_location(&program, POSITION, "position");
    context.bind_attrib_location(&program, COLOUR, "colour");
    context.link_program(&program);
    if context
        .get_program_parameter(&program, Gl::LINK_STATUS)
        .is_truthy()
    {
        Ok(program)
    } else {
        Err(CanvasError::Shader(
            context.get_program_info_log(&program).unwrap_or_default(),
        ))
    }
}
