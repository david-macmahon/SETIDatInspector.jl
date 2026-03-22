using Tachikoma, Match, Tables
using DelimitedFiles, StructArrays
#using SeticoreCapnp
@tachikoma_app

#---
# Model


@kwdef mutable struct TUIApp <: Model
    quit::Bool = false
    tick::Int = 0

    log::ScrollPane = ScrollPane(["scroll 1", "scroll 2", "scroll 3"]; following=true, block=Block(title="Log"))
end

should_quit(m::TUIApp) = m.quit

#---
# Controller (update!)

function update!(m::TUIApp, evt::KeyEvent)
    push_line!(m.log, string(evt))
    @match (evt.key, evt.char) begin
        (:escape, _) || (:char, 'q') => (m.quit = true)
        _ => nothing
    end
end

#---
# view

function view(m::TUIApp, f::Frame)
    m.tick += 1
    buf = f.buffer

    # Render border block
    inner = render(Block(title="TUIApp"), f.area, buf)

    # Split layout
    ddarea, sparea = split_layout(Layout(Vertical, [Min(1), Fill()]), inner)

    render(DropDown(["one", "two", "three"]), ddarea, buf)
    render(m.log, sparea, buf)

    # Status bar pinned to the bottom edge of the terminal
    render(StatusBar(
        left=[Span(" tick=$(m.tick)")],
        right=[Span("Esc to quit ")]
    ), Rect(f.area.x+2, bottom(f.area), f.area.width-4, 1), buf)
end

#---
# Run app

tuiapp = TUIApp()
app(tuiapp)
