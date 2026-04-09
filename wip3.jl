using Tachikoma, Match
using CairoMakie
using CairoMakie.Cairo: CairoImageSurface, CairoSurfaceImage
using CairoMakie.Colors
using Tachikoma: Rect, bottom
@tachikoma_app

#---
# Model

@kwdef mutable struct DemoApp <: Model
    quit::Bool = false
    tick::Int = 0

    # Data
    xs = rand(10)
    ys = Observable(rand(10))

    # CairoMakie objects
    fig::Figure = Figure(sz=(0,0))
    surf::CairoSurfaceImage{RGB24} = CairoImageSurface(RGB24[;;])
    screen::CairoMakie.Screen = CairoMakie.Screen()

    # Tachikoma object
    img::PixelImage = PixelImage(0,0)
end

should_quit(m::DemoApp) = m.quit

colorrgb(rgb24) = ColorRGB(((rgb24.color .>> (16, 8, 0)) .% UInt8)...)

#---
# Controller (update!)

function update!(m::DemoApp, evt::KeyEvent)
    @match (evt.key, evt.char) begin
        (:escape, _) || (:char, 'q') => (m.quit = true)
        _ => nothing
    end
end

#---
# view

function view(m::DemoApp, frame::Frame)
    m.tick += 1
    buf = frame.buffer

    # Render border block
    inner = render(Block(title="CairoMakie/Tachikoma"), frame.area, buf)

    if inner.width >= 2 && inner.height >= 2
        # Move points upward
        m.ys[] .+= 0.01
        # Find which ones (if any) have gone off the top
        goners = findall(>(1), m.ys[])
        m.xs[goners] .= rand(length(goners))
        m.ys[][goners] .= 0

        # Determine pixel size of inner area
        sz = Tachikoma._pixelimage_pixel_dims(inner.width, inner.height)
        if sz != size(m.surf.data)
            m.fig = Figure(; size=sz)
            ax = Axis(m.fig[1,1]; limits=((0,1), (0,1)))
            scatter!(ax, m.xs, m.ys; markersize=30)
            m.surf = CairoImageSurface(Matrix{RGB24}(undef, sz))
            conf = Makie.merge_screen_config(CairoMakie.ScreenConfig, Dict(:px_per_unit => 1))
            m.screen = CairoMakie.Screen(m.fig.scene, conf, m.surf)
            m.img = PixelImage(inner.width, inner.height)
        else
            notify(m.ys)
        end

        CairoMakie.cairo_draw(m.screen, m.fig.scene)
        map!(colorrgb, m.img.pixels, PermutedDimsArray(m.surf.data, (2,1)))

        render(m.img, inner, frame; tick=m.tick)
    end

    # Status bar pinned to the bottom edge of the terminal
    render(StatusBar(left=[Span(" Esc to quit ")]),
        Rect(frame.area.x+2, bottom(frame.area), frame.area.width-4, 1), buf)
end

#---
# Run app

demoapp = DemoApp()
app(demoapp)
