using Tachikoma, Match, ColorSchemes, ColorTypes, SeticoreCapnp, Tables
@tachikoma_app

#---
# Utility/helper functions

function colorrgb(rgb::RGB)
    r, g, b = round.(UInt8, (rgb.r, rgb.g, rgb.b).*typemax(UInt8))
    ColorRGB(r, g, b)
end

function colorize!(dst::AbstractMatrix{<:ColorRGB}, m::AbstractMatrix{<:Real}, cmap, lo, hi)
    dst .= colorrgb.(get.(Ref(cmap), (m.-lo)./(hi-lo)))
end

colorize!(dst::AbstractMatrix{<:ColorRGB}, m::AbstractMatrix{<:Real}, cmap) = colorize!(dst, m, cmap, extrema(m)...)

function colorize(m::AbstractMatrix{<:Real}, cmap, lo, hi)
    dst = Matrix{ColorRGB}(undef, size(m))
    colorize!(dst, m, cmap, lo, hi)
end

colorize(m::AbstractMatrix{<:Real}, cmap) = colorize(m, cmap, extrema(m)...)
#---
# Model

@kwdef mutable struct Hit5ExplorerModel <: Model
    quit::Bool = false
    tick::Int = 0

    data::Matrix{Float32} = Float32[;;]
    lo::Float32 = NaN32
    hi::Float32 = NaN32
    cmap::ColorScheme = ColorSchemes.turbo
end

#---
# Init

function init!(m::Hit5ExplorerModel, terminal::Terminal)
    m.data = rand(Float32, 5, 10)
    m.lo, m.hi = extrema(m.data)
end

#---
# View (plus helpers)

function reindex(iin, nin, nout)
    clamp(round(Int, (iin - 0.5) / nin * nout + 0.5, RoundNearestTiesUp), 1, nout)
end

function _draw_heatmap!(img::PixelImage, m::Hit5ExplorerModel)
    pw, ph = img.pixel_w, img.pixel_h
    (pw < 2 || ph < 2) && return
    pixels = img.pixels

    nchan, ntime = size(m.data)

    # For each pixel column
    @inbounds for py in 1:ph
        # Map pixel row to time column
        #tcol = clamp(round(Int, (py - 0.5) / ph * ntime) + 1, 1, ntime)
        tcol = reindex(py, ph, ntime)

        # For each pixel row
        @inbounds for px in 1:pw
            # Map pixel column to channel row
            crow = reindex(px, pw, nchan)
            # Get color
            pixels[py, px] = colorrgb(get(m.cmap, m.data[crow, tcol]))
        end
    end
end

function _render_heatmap(area::Rect, frame::Frame, m::Hit5ExplorerModel)
    blk = Block(title="Spectrogram")
    inner = render(blk, area, frame.buffer)
    if inner.width >= 2 && inner.height >= 2
        img = PixelImage(inner.width, inner.height)
        _draw_heatmap!(img, m)
        render(img, inner, frame; tick=m.tick)
    end
end

function view(m::Hit5ExplorerModel, f::Frame)
    m.tick += 1

    # Render border block
    #inner = render(Block(title="Hit5 Explorer"), f.area, buf)

    _render_heatmap(f.area, f, m::Hit5ExplorerModel)
end 

#---
# Controller

function update!(m::Hit5ExplorerModel, evt::KeyEvent)
    @match (evt.key, evt.char) begin
        (:escape, _) || (:char, 'q') => (m.quit = true)
    end
end

#---
# Additional Tchikoma interface methods

should_quit(m::Hit5ExplorerModel) = m.quit

#---

@info "starting app in 1 second"
sleep(1)
app(Hit5ExplorerModel())
