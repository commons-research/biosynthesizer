//! The situations of the chemical-space view and what each event does in each of them.
//!
//! [`step`] is the whole table. It touches no browser type, so every line of it is tested as written.

use super::geometry::Point;

/// Pixels a pressed pointer travels before the press becomes a pan.
const PAN_THRESHOLD: f64 = 4.0;
/// Pixels an arrow key moves the view by.
const KEY_STEP: f64 = 40.0;
/// Factor one press of the plus key zooms by.
const KEY_ZOOM: f64 = 1.25;

/// One pointer on the canvas, a mouse, a pen or a finger.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Pointer {
    /// Identifier the browser gives the pointer while it is down.
    pub(crate) id: i32,
    /// Where it is, in canvas pixels.
    pub(crate) at: Point,
}

/// What the view is doing.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Situation {
    /// The position and branch files are on their way.
    Loading,
    /// A file failed or the browser gave no WebGL2 context.
    Unavailable,
    /// Drawn, with at most a press that has not moved yet.
    Idle {
        /// The pointer that went down and has stayed within the pan threshold.
        pressed: Option<Pointer>,
    },
    /// One or two pointers drag the view.
    Panning {
        /// The pointer that started the pan, or the one that stayed.
        first: Pointer,
        /// A second finger, which turns the pan into a pinch.
        second: Option<Pointer>,
    },
    /// A rectangle follows the pointer.
    Marking {
        /// Identifier of the pointer that draws.
        pointer: i32,
        /// Corner where the pointer went down.
        from: Point,
        /// Corner under the pointer.
        to: Point,
    },
    /// The browser took the graphics context away.
    Lost,
}

/// A key the view answers to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Key {
    /// Left arrow.
    Left,
    /// Right arrow.
    Right,
    /// Up arrow.
    Up,
    /// Down arrow.
    Down,
    /// Plus.
    Closer,
    /// Minus.
    Further,
    /// Zero.
    Reset,
    /// Escape.
    Escape,
}

/// Something that happens to the view.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Event {
    /// Both files arrived and fit the atlas.
    Loaded,
    /// A file failed or the browser gave no WebGL2 context.
    Failed,
    /// A pointer went down, with or without the shift key.
    Down {
        /// The pointer.
        pointer: Pointer,
        /// Whether the shift key is held.
        shift: bool,
    },
    /// A pointer moved.
    Move(Pointer),
    /// A pointer went up.
    Up(Pointer),
    /// The pointer left the canvas or the browser cancelled it.
    Gone,
    /// The wheel turned, or a trackpad was pinched.
    Wheel {
        /// Where the pointer is.
        at: Point,
        /// Factor to zoom by, above one to come closer.
        factor: f64,
    },
    /// A key went down while the canvas has the focus.
    Key(Key),
    /// The selection of the page or the colour layer changed.
    Recolour,
    /// The canvas changed size.
    Resized,
    /// The tab went out of sight.
    Hidden,
    /// The browser took the graphics context away.
    ContextLost,
    /// The browser gave the graphics context back.
    ContextRestored,
}

/// What the component does after a step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Effect {
    /// Build the program, the buffers and the picking grid, then draw.
    Build,
    /// Move the view by `by` pixels, then zoom by `factor` about `about` or about the centre of the canvas, then draw.
    Camera {
        /// Pixels the drawing moves by.
        by: Point,
        /// Factor to zoom by.
        factor: f64,
        /// Pixel that stays still while zooming.
        about: Option<Point>,
    },
    /// Show the whole layout again, then draw.
    Reset,
    /// Name the structure nearest to this pixel.
    Hover(Point),
    /// Take the tooltip away.
    DropTooltip,
    /// Open the card of the structure nearest to this pixel.
    Open(Point),
    /// Select the structures inside the rectangle between two pixels, or clear the region when it holds none.
    Select {
        /// One corner.
        from: Point,
        /// The opposite corner.
        to: Point,
    },
    /// Clear the region.
    ClearRegion,
    /// Upload the colours again, then draw.
    Recolour,
    /// Take the size of the canvas, then draw.
    Resize,
}

/// The situation after `event` and what the component has to do.
pub(crate) fn step(situation: Situation, event: Event) -> (Situation, Option<Effect>) {
    const IDLE: Situation = Situation::Idle { pressed: None };
    match (situation, event) {
        (Situation::Loading, Event::Loaded) | (Situation::Lost, Event::ContextRestored) => {
            (IDLE, Some(Effect::Build))
        }
        (Situation::Loading, Event::Failed) => (Situation::Unavailable, None),
        (Situation::Loading | Situation::Unavailable | Situation::Lost, _)
        | (_, Event::Loaded | Event::Failed | Event::ContextRestored) => (situation, None),
        (_, Event::ContextLost) => (Situation::Lost, None),
        (_, Event::Hidden) => (IDLE, None),
        (_, Event::Recolour) => (situation, Some(Effect::Recolour)),
        (_, Event::Resized) => (situation, Some(Effect::Resize)),
        (Situation::Idle { pressed }, event) => idle(pressed, event),
        (Situation::Panning { first, second }, event) => panning(first, second, event),
        (Situation::Marking { pointer, from, to }, event) => marking(pointer, from, to, event),
    }
}

/// The step of a drawn view that is not panning or marking, with `pressed` down and still within the pan threshold.
fn idle(pressed: Option<Pointer>, event: Event) -> (Situation, Option<Effect>) {
    let stay = Situation::Idle { pressed };
    let released = Situation::Idle { pressed: None };
    match (event, pressed) {
        (
            Event::Down {
                pointer,
                shift: true,
            },
            None,
        ) => (
            Situation::Marking {
                pointer: pointer.id,
                from: pointer.at,
                to: pointer.at,
            },
            Some(Effect::DropTooltip),
        ),
        (Event::Down { pointer, .. }, None) => (
            Situation::Idle {
                pressed: Some(pointer),
            },
            Some(Effect::DropTooltip),
        ),
        (Event::Down { pointer, .. }, Some(first)) if pointer.id != first.id => (
            Situation::Panning {
                first,
                second: Some(pointer),
            },
            None,
        ),
        (Event::Move(pointer), None) => (stay, Some(Effect::Hover(pointer.at))),
        (Event::Move(pointer), Some(first)) if pointer.id == first.id => {
            let by = [pointer.at[0] - first.at[0], pointer.at[1] - first.at[1]];
            if by[0].hypot(by[1]) < PAN_THRESHOLD {
                (stay, None)
            } else {
                (
                    Situation::Panning {
                        first: pointer,
                        second: None,
                    },
                    Some(moved(by)),
                )
            }
        }
        (Event::Up(pointer), Some(first)) if pointer.id == first.id => {
            (released, Some(Effect::Open(pointer.at)))
        }
        (Event::Gone, _) => (released, Some(Effect::DropTooltip)),
        (Event::Wheel { at, factor }, _) => (stay, Some(zoomed(factor, Some(at)))),
        (Event::Key(key), _) => (stay, Some(key_effect(key))),
        _ => (stay, None),
    }
}

/// The step of a view dragged by `first`, and pinched when `second` is down too.
fn panning(first: Pointer, second: Option<Pointer>, event: Event) -> (Situation, Option<Effect>) {
    let stay = Situation::Panning { first, second };
    match (event, second) {
        (Event::Down { pointer, .. }, None) if pointer.id != first.id => (
            Situation::Panning {
                first,
                second: Some(pointer),
            },
            None,
        ),
        (Event::Move(pointer), None) if pointer.id == first.id => (
            Situation::Panning {
                first: pointer,
                second: None,
            },
            Some(moved([
                pointer.at[0] - first.at[0],
                pointer.at[1] - first.at[1],
            ])),
        ),
        (Event::Move(pointer), Some(other)) if pointer.id == first.id => {
            pinched([first, other], [pointer, other])
        }
        (Event::Move(pointer), Some(other)) if pointer.id == other.id => {
            pinched([first, other], [first, pointer])
        }
        (Event::Up(pointer), None) if pointer.id == first.id => {
            (Situation::Idle { pressed: None }, None)
        }
        (Event::Up(pointer), Some(other)) if pointer.id == first.id => (
            Situation::Panning {
                first: other,
                second: None,
            },
            None,
        ),
        (Event::Up(pointer), Some(other)) if pointer.id == other.id => (
            Situation::Panning {
                first,
                second: None,
            },
            None,
        ),
        (Event::Gone, _) => (Situation::Idle { pressed: None }, None),
        (Event::Wheel { at, factor }, _) => (stay, Some(zoomed(factor, Some(at)))),
        _ => (stay, None),
    }
}

/// The step of a view on which the pointer `pointer` draws a rectangle from `from` to `to`.
fn marking(pointer: i32, from: Point, to: Point, event: Event) -> (Situation, Option<Effect>) {
    let released = Situation::Idle { pressed: None };
    match event {
        Event::Move(moved) if moved.id == pointer => (
            Situation::Marking {
                pointer,
                from,
                to: moved.at,
            },
            None,
        ),
        Event::Up(lifted) if lifted.id == pointer => (
            released,
            Some(Effect::Select {
                from,
                to: lifted.at,
            }),
        ),
        Event::Gone | Event::Key(Key::Escape) => (released, None),
        _ => (Situation::Marking { pointer, from, to }, None),
    }
}

/// The view after two pointers went from `before` to `after`, moved by the shift of their midpoint and zoomed by the change of their distance.
fn pinched(before: [Pointer; 2], after: [Pointer; 2]) -> (Situation, Option<Effect>) {
    let midpoint = |[one, other]: [Pointer; 2]| {
        [
            f64::midpoint(one.at[0], other.at[0]),
            f64::midpoint(one.at[1], other.at[1]),
        ]
    };
    let distance =
        |[one, other]: [Pointer; 2]| (one.at[0] - other.at[0]).hypot(one.at[1] - other.at[1]);
    let from = midpoint(before);
    let to = midpoint(after);
    let apart = distance(before);
    let factor = if apart > 0.0 {
        distance(after) / apart
    } else {
        1.0
    };
    (
        Situation::Panning {
            first: after[0],
            second: Some(after[1]),
        },
        Some(Effect::Camera {
            by: [to[0] - from[0], to[1] - from[1]],
            factor,
            about: Some(to),
        }),
    )
}

/// The effect that moves the drawing by `by` pixels.
const fn moved(by: Point) -> Effect {
    Effect::Camera {
        by,
        factor: 1.0,
        about: None,
    }
}

/// The effect that zooms by `factor` about `about`, or about the centre of the canvas.
const fn zoomed(factor: f64, about: Option<Point>) -> Effect {
    Effect::Camera {
        by: [0.0, 0.0],
        factor,
        about,
    }
}

/// What a key does to an idle view.
const fn key_effect(key: Key) -> Effect {
    match key {
        Key::Left => moved([KEY_STEP, 0.0]),
        Key::Right => moved([-KEY_STEP, 0.0]),
        Key::Up => moved([0.0, KEY_STEP]),
        Key::Down => moved([0.0, -KEY_STEP]),
        Key::Closer => zoomed(KEY_ZOOM, None),
        Key::Further => zoomed(1.0 / KEY_ZOOM, None),
        Key::Reset => Effect::Reset,
        Key::Escape => Effect::ClearRegion,
    }
}

#[cfg(test)]
mod tests {
    use super::{Effect, Event, Key, Pointer, Situation, step};

    const IDLE: Situation = Situation::Idle { pressed: None };

    fn pointer(id: i32, horizontal: f64, vertical: f64) -> Pointer {
        Pointer {
            id,
            at: [horizontal, vertical],
        }
    }

    fn pressed() -> Situation {
        Situation::Idle {
            pressed: Some(pointer(1, 10.0, 10.0)),
        }
    }

    fn panning() -> Situation {
        Situation::Panning {
            first: pointer(1, 10.0, 10.0),
            second: None,
        }
    }

    fn pinching() -> Situation {
        Situation::Panning {
            first: pointer(1, 10.0, 10.0),
            second: Some(pointer(2, 30.0, 10.0)),
        }
    }

    fn marking() -> Situation {
        Situation::Marking {
            pointer: 1,
            from: [10.0, 10.0],
            to: [20.0, 25.0],
        }
    }

    /// Checks that `event` leaves each of `situations` as it is and asks for nothing.
    fn assert_ignored(event: Event, situations: &[Situation]) {
        for &situation in situations {
            assert_eq!(step(situation, event), (situation, None), "{situation:?}");
        }
    }

    #[test]
    fn arriving_files_build_the_view_only_while_it_loads() {
        assert_eq!(
            step(Situation::Loading, Event::Loaded),
            (IDLE, Some(Effect::Build))
        );
        assert_ignored(
            Event::Loaded,
            &[
                Situation::Unavailable,
                IDLE,
                panning(),
                marking(),
                Situation::Lost,
            ],
        );
    }

    #[test]
    fn a_failure_makes_a_loading_view_unavailable_for_good() {
        assert_eq!(
            step(Situation::Loading, Event::Failed),
            (Situation::Unavailable, None)
        );
        assert_ignored(
            Event::Failed,
            &[
                Situation::Unavailable,
                IDLE,
                panning(),
                marking(),
                Situation::Lost,
            ],
        );
    }

    #[test]
    fn a_pointer_down_is_remembered_and_with_shift_starts_a_rectangle() {
        let down = |shift| Event::Down {
            pointer: pointer(1, 10.0, 10.0),
            shift,
        };
        assert_eq!(
            step(IDLE, down(false)),
            (pressed(), Some(Effect::DropTooltip))
        );
        assert_eq!(
            step(IDLE, down(true)),
            (
                Situation::Marking {
                    pointer: 1,
                    from: [10.0, 10.0],
                    to: [10.0, 10.0],
                },
                Some(Effect::DropTooltip)
            )
        );
        assert_ignored(
            down(false),
            &[
                Situation::Loading,
                Situation::Unavailable,
                marking(),
                Situation::Lost,
            ],
        );
    }

    #[test]
    fn a_pointer_move_names_a_structure_pans_after_four_pixels_or_resizes_the_rectangle() {
        assert_eq!(
            step(IDLE, Event::Move(pointer(1, 50.0, 60.0))),
            (IDLE, Some(Effect::Hover([50.0, 60.0])))
        );
        assert_eq!(
            step(pressed(), Event::Move(pointer(1, 12.0, 12.0))),
            (pressed(), None)
        );
        assert_eq!(
            step(pressed(), Event::Move(pointer(1, 14.0, 10.0))),
            (
                Situation::Panning {
                    first: pointer(1, 14.0, 10.0),
                    second: None,
                },
                Some(Effect::Camera {
                    by: [4.0, 0.0],
                    factor: 1.0,
                    about: None,
                })
            )
        );
        assert_eq!(
            step(panning(), Event::Move(pointer(1, 7.0, 15.0))),
            (
                Situation::Panning {
                    first: pointer(1, 7.0, 15.0),
                    second: None,
                },
                Some(Effect::Camera {
                    by: [-3.0, 5.0],
                    factor: 1.0,
                    about: None,
                })
            )
        );
        assert_eq!(
            step(marking(), Event::Move(pointer(1, 40.0, 5.0))),
            (
                Situation::Marking {
                    pointer: 1,
                    from: [10.0, 10.0],
                    to: [40.0, 5.0],
                },
                None
            )
        );
        assert_ignored(
            Event::Move(pointer(1, 50.0, 60.0)),
            &[Situation::Loading, Situation::Unavailable, Situation::Lost],
        );
        assert_ignored(Event::Move(pointer(7, 50.0, 60.0)), &[panning(), marking()]);
    }

    #[test]
    fn a_pointer_up_opens_a_card_ends_a_pan_or_selects_the_rectangle() {
        assert_eq!(
            step(pressed(), Event::Up(pointer(1, 11.0, 10.0))),
            (IDLE, Some(Effect::Open([11.0, 10.0])))
        );
        assert_eq!(
            step(panning(), Event::Up(pointer(1, 90.0, 90.0))),
            (IDLE, None)
        );
        assert_eq!(
            step(marking(), Event::Up(pointer(1, 40.0, 5.0))),
            (
                IDLE,
                Some(Effect::Select {
                    from: [10.0, 10.0],
                    to: [40.0, 5.0],
                })
            )
        );
        assert_ignored(
            Event::Up(pointer(1, 11.0, 10.0)),
            &[
                Situation::Loading,
                Situation::Unavailable,
                IDLE,
                Situation::Lost,
            ],
        );
        assert_ignored(
            Event::Up(pointer(7, 11.0, 10.0)),
            &[pressed(), panning(), marking()],
        );
    }

    #[test]
    fn a_second_pointer_turns_a_press_or_a_pan_into_a_pinch() {
        let second = Event::Down {
            pointer: pointer(2, 30.0, 10.0),
            shift: false,
        };
        assert_eq!(step(pressed(), second), (pinching(), None));
        assert_eq!(step(panning(), second), (pinching(), None));
        let third = Event::Down {
            pointer: pointer(3, 99.0, 99.0),
            shift: false,
        };
        assert_ignored(third, &[pinching(), marking()]);
    }

    #[test]
    fn two_moving_pointers_move_the_view_by_their_midpoint_and_zoom_by_their_distance() {
        assert_eq!(
            step(pinching(), Event::Move(pointer(2, 50.0, 10.0))),
            (
                Situation::Panning {
                    first: pointer(1, 10.0, 10.0),
                    second: Some(pointer(2, 50.0, 10.0)),
                },
                Some(Effect::Camera {
                    by: [10.0, 0.0],
                    factor: 2.0,
                    about: Some([30.0, 10.0]),
                })
            )
        );
        assert_eq!(
            step(pinching(), Event::Move(pointer(1, 10.0, 25.0))),
            (
                Situation::Panning {
                    first: pointer(1, 10.0, 25.0),
                    second: Some(pointer(2, 30.0, 10.0)),
                },
                Some(Effect::Camera {
                    by: [0.0, 7.5],
                    factor: 1.25,
                    about: Some([20.0, 17.5]),
                })
            )
        );
    }

    #[test]
    fn lifting_one_of_two_pointers_goes_on_panning_with_the_other() {
        assert_eq!(
            step(pinching(), Event::Up(pointer(1, 10.0, 10.0))),
            (
                Situation::Panning {
                    first: pointer(2, 30.0, 10.0),
                    second: None,
                },
                None
            )
        );
        assert_eq!(
            step(pinching(), Event::Up(pointer(2, 31.0, 10.0))),
            (panning(), None)
        );
    }

    #[test]
    fn a_pointer_that_leaves_ends_what_it_was_doing_without_selecting() {
        assert_eq!(step(IDLE, Event::Gone), (IDLE, Some(Effect::DropTooltip)));
        assert_eq!(
            step(pressed(), Event::Gone),
            (IDLE, Some(Effect::DropTooltip))
        );
        assert_eq!(step(panning(), Event::Gone), (IDLE, None));
        assert_eq!(step(pinching(), Event::Gone), (IDLE, None));
        assert_eq!(step(marking(), Event::Gone), (IDLE, None));
        assert_ignored(
            Event::Gone,
            &[Situation::Loading, Situation::Unavailable, Situation::Lost],
        );
    }

    #[test]
    fn the_wheel_zooms_about_the_pointer_except_while_marking() {
        let wheel = Event::Wheel {
            at: [100.0, 50.0],
            factor: 1.5,
        };
        let zoom = Some(Effect::Camera {
            by: [0.0, 0.0],
            factor: 1.5,
            about: Some([100.0, 50.0]),
        });
        assert_eq!(step(IDLE, wheel), (IDLE, zoom));
        assert_eq!(step(panning(), wheel), (panning(), zoom));
        assert_ignored(
            wheel,
            &[
                Situation::Loading,
                Situation::Unavailable,
                marking(),
                Situation::Lost,
            ],
        );
    }

    #[test]
    fn keys_move_zoom_and_reset_an_idle_view_and_escape_clears_or_drops() {
        let camera = |by, factor| {
            Some(Effect::Camera {
                by,
                factor,
                about: None,
            })
        };
        for (key, effect) in [
            (Key::Left, camera([40.0, 0.0], 1.0)),
            (Key::Right, camera([-40.0, 0.0], 1.0)),
            (Key::Up, camera([0.0, 40.0], 1.0)),
            (Key::Down, camera([0.0, -40.0], 1.0)),
            (Key::Closer, camera([0.0, 0.0], 1.25)),
            (Key::Further, camera([0.0, 0.0], 0.8)),
            (Key::Reset, Some(Effect::Reset)),
            (Key::Escape, Some(Effect::ClearRegion)),
        ] {
            assert_eq!(step(IDLE, Event::Key(key)), (IDLE, effect), "{key:?}");
            assert_ignored(
                Event::Key(key),
                &[
                    Situation::Loading,
                    Situation::Unavailable,
                    panning(),
                    Situation::Lost,
                ],
            );
        }
        assert_eq!(step(marking(), Event::Key(Key::Escape)), (IDLE, None));
        assert_ignored(Event::Key(Key::Left), &[marking()]);
        assert_ignored(Event::Key(Key::Reset), &[marking()]);
    }

    #[test]
    fn a_new_selection_or_colour_layer_recolours_a_drawn_view() {
        for situation in [IDLE, pressed(), panning(), marking()] {
            assert_eq!(
                step(situation, Event::Recolour),
                (situation, Some(Effect::Recolour))
            );
        }
        assert_ignored(
            Event::Recolour,
            &[Situation::Loading, Situation::Unavailable, Situation::Lost],
        );
    }

    #[test]
    fn a_resized_canvas_takes_its_size_while_the_view_is_drawn() {
        for situation in [IDLE, panning(), marking()] {
            assert_eq!(
                step(situation, Event::Resized),
                (situation, Some(Effect::Resize))
            );
        }
        assert_ignored(
            Event::Resized,
            &[Situation::Loading, Situation::Unavailable, Situation::Lost],
        );
    }

    #[test]
    fn a_hidden_tab_ends_a_pan_and_drops_a_rectangle() {
        for situation in [IDLE, pressed(), panning(), pinching(), marking()] {
            assert_eq!(
                step(situation, Event::Hidden),
                (IDLE, None),
                "{situation:?}"
            );
        }
        assert_ignored(
            Event::Hidden,
            &[Situation::Loading, Situation::Unavailable, Situation::Lost],
        );
    }

    #[test]
    fn a_lost_context_stops_a_drawn_view() {
        for situation in [IDLE, pressed(), panning(), marking()] {
            assert_eq!(
                step(situation, Event::ContextLost),
                (Situation::Lost, None),
                "{situation:?}"
            );
        }
        assert_ignored(
            Event::ContextLost,
            &[Situation::Loading, Situation::Unavailable, Situation::Lost],
        );
    }

    #[test]
    fn a_restored_context_builds_a_lost_view_again() {
        assert_eq!(
            step(Situation::Lost, Event::ContextRestored),
            (IDLE, Some(Effect::Build))
        );
        assert_ignored(
            Event::ContextRestored,
            &[
                Situation::Loading,
                Situation::Unavailable,
                IDLE,
                panning(),
                marking(),
            ],
        );
    }
}
