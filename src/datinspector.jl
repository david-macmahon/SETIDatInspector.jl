module DatInspector

using Tachikoma, Match
using DelimitedFiles, StructArrays
using HDF5, H5Zbitshuffle, Blio, Dates
using DimensionalData
using FrequencyDriftRateTransforms
using Memoize
using SETIDatFiles
using Statistics
using CairoMakie
using CairoMakie.Cairo: CairoImageSurface, CairoSurfaceImage
using CairoMakie.Colors
using Tachikoma: Fixed, Rect, bottom
using PrecompileTools
@tachikoma_app

#---
# Include helper files
include("dedrift.jl")
#---
# Model

@enum PlotType spectrogram_plot integrated_power_plot fdr_plot

@kwdef mutable struct DatInspectorModel <: Model
    quit::Bool = false
    tick::Int = 0
    showlog::Bool = false

    cwd::String = cwd()
    hits::StructArray{DatFileHit} = StructArray(DatFileHit[])

    datname::String = ""
    fbh5name::String = ""
    fbh5::Union{Nothing,HDF5.File,IO} = nothing
    fbh::Union{Nothing,Filterbank.Header} = nothing

    # Spectrogram and de-drifted spectrogram around hit
    loadedhitidx = 0 # 0 means no spectrogram
    spectrogram::AbstractMatrix{Float32} = Float32[;;]
    spectrogram_dd::AbstractMatrix{Float32} = Float32[;;]
    fdr::AbstractMatrix{Float32} = Float32[;;]

    # Plotting related things

    # CairoMakie objects
    plottype::PlotType = spectrogram_plot
    fig::Figure = Figure(sz=(0,0))
    surf::CairoSurfaceImage{RGB24} = CairoImageSurface(RGB24[;;])
    screen::CairoMakie.Screen = CairoMakie.Screen()

    # Tachikoma object
    img::PixelImage = PixelImage(0,0)

    # More widgets
    filelist::SelectableList = SelectableList(lsdir(cwd))
    hitstable::DataTable = DataTable(DataColumn[])
    hitdropdown::DropDown = DropDown(String[])
    log::ScrollPane = ScrollPane(String[]; following=true, block=Block(title="Log"))

    focused::Int = 1 # 1 = file list, 2 = drop down
    transform::Union{typeof(identity),typeof(log10)} = identity
end

should_quit(m::DatInspectorModel) = m.quit

#---
# Utility/helper functions

mjd2datetime(mjd) = julian2datetime(mjd + 2_400_000.5)

function label(t::PlotType)
    t == spectrogram_plot      ? "Spectrogram plots" :
    t == integrated_power_plot ? "Integrated power plots" :
    t == fdr_plot ? "Frequency Drift Rate (FDR) plot" : "Unknown plot"
end

function colorrgba(rgb24::RGB24)
    a, r, g, b = (rgb24.color .>> (24, 16, 8, 0)) .% UInt8
    ColorRGBA(r, g, b, a)
end

focused(m) = (m.filelist, m.hitstable)[m.focused]
focus_next!(m) = m.focused = m.focused >= 2 ? 1 : m.focused + 1
focus_prev!(m) = m.focused = m.focused <= 1 ? 2 : m.focused - 1

issubdir(d) = s->isdir(joinpath(d,s))

function lsdir(d)
    contents = filter(!startswith("."), readdir(d))
    dirs = filter(s->isdir(joinpath(d,s)), contents)
    files = filter(f->isfile(joinpath(d,f)), filter(p->endswith(p,".dat"), contents))

    [
        # Put "../" entry first unless we are in the root directory
        (d=="/" ? ListItem[] : [ListItem("../", tstyle(:secondary))]);
        # List directories (with trailing "/") first
        map(dirs) do d
             ListItem(d * "/", tstyle(:secondary))
        end;
        # List dat files only
        map(files) do f
            ListItem(f)#, tstyle(endswith(f, ".hits") ? :text : :text_dim))
        end
    ]
end

function update_filelist!(m::DatInspectorModel, dir::AbstractString, tick=0)
    m.filelist.items = lsdir(dir)
    m.filelist.selected = 1
    m.filelist.tick = tick
    m.filelist
end

function make_hitstable!(m)
    m.hitstable = DataTable([
        # Must be `Vector` so use `collect`
        DataColumn("Idx", collect(axes(m.hits, 1))),
        DataColumn("Freq (MHz)", m.hits.freq_start),
        DataColumn("DR (Hz/s)", m.hits.Drift_Rate),
        DataColumn("SNR", m.hits.SNR),
        DataColumn("Coarse", m.hits.Coarse_Channel_Number),
        DataColumn("Fine", m.hits.Index)
    ]; selected=1)
end

function chdir!(m::DatInspectorModel, idx = m.filelist.selected)
    entry = m.filelist.items[idx].content
    olddir = basename(m.cwd)
    newdir = normpath(m.cwd, entry)
    if newdir != "/" && endswith(newdir, "/")
        newdir = chop(newdir)
    end
    if isdir(newdir)
        try
            update_filelist!(m, newdir, m.tick)
            if m.cwd != "/" && idx == 1
                m.filelist.selected = something(findfirst(i->i.content == olddir*"/", m.filelist.items), 1)
            end
            m.cwd = newdir
        catch e
            push_line!(m.log, string(e))
        end
    end
end

function activate!(m::DatInspectorModel)
    idx = m.filelist.selected
    entry = m.filelist.items[idx].content
    path = normpath(m.cwd, entry)
    if isdir(path)
        chdir!(m)
    elseif endswith(path, ".dat") && isfile(path)
        m.datname, m.fbh5name, m.hits = loaddat(path)
        make_hitstable!(m)
        # Close any open FBH5 file and forget any Filterbank.Header
        m.fbh5 !== nothing && close(m.fbh5)
        m.fbh = nothing
        # Construct absolute path to FBH5 file, open, and read header
        absfbh5 = joinpath(dirname(m.datname), basename(m.fbh5name))
        if isfile(absfbh5)
            if endswith(m.fbh5name, ".fil")
                m.fbh5 = open(absfbh5)
                m.fbh = read(Filterbank.Header, m.fbh5)
            elseif HDF5.ishdf5(absfbh5)
                m.fbh5 = h5open(absfbh5)
                m.fbh = Filterbank.Header(m.fbh5)
            end
            # Load hit
            loadhit!(m)
        else
            push_line!(m.log, "fbh5 file not found: $(Base.ctruncate(basename(absfbh5), 60))")
        end
    end
end

function loaddat(datname)
    hdr, hits = readdat(StructArray, datname; fix_freq_end=true)
    (datname, hdr.fbh5name, hits)
end

function toggle_transform!(m::DatInspectorModel)
    # Disable transform toggle when plottype is integrated_power_plot
    m.plottype == integrated_power_plot && return

    # Toggling too many times could make the data wacky
    if m.transform == log10
        m.transform = identity
        # Un-log10 the data
        m.spectrogram .= 10 .^ (m.spectrogram)
        m.spectrogram_dd .= 10 .^ (m.spectrogram_dd)
    else # m.transform == identity
        m.transform = log10
        # Log10 the data
        m.spectrogram .= log10.(m.spectrogram)
        m.spectrogram_dd .= log10.(m.spectrogram_dd)
    end

    # Nuke surface to force redraw
    m.surf = CairoImageSurface(RGB24[;;])
    nothing
end

function toggle_plottype!(m::DatInspectorModel)
    if m.plottype == spectrogram_plot
        m.plottype = integrated_power_plot
        # Switch to linear/identity transform if needed
        if m.transform == log10
            m.transform = identity
            # Un-log10 the data
            m.spectrogram .= 10 .^ (m.spectrogram)
            m.spectrogram_dd .= 10 .^ (m.spectrogram_dd)
        end
    elseif m.plottype == integrated_power_plot
        m.plottype = fdr_plot
    else # m.plottype == fdr_plot
        m.plottype = spectrogram_plot
    end

    # Nuke surface to force redraw
    m.surf = CairoImageSurface(RGB24[;;])
    nothing
end

function make_fig!(m::DatInspectorModel, area)
    # Determine pixel size of area
    sz = Tachikoma._pixelimage_pixel_dims(area.width, area.height)
    # If size hasn't changed, do nothing
    sz == size(m.surf.data) && return

    # TODO memoize all size related objects stored in model here

    # Collect hit metadata
    hitidx = m.loadedhitidx
    dr = m.hits.Drift_Rate[hitidx]
    snr =  m.hits.SNR[hitidx]
    fstart = m.hits.freq_start[hitidx]
    src = m.fbh[:source_name]
    tstart = mjd2datetime(m.fbh[:tstart])

    # Make figure
    m.fig = Figure(; size=sz)

    title = "$src \u2502 $tstart \u2502 Hit $hitidx"
    subtitle = "DR $dr \u2502 SNR $snr \u2502 Freq $fstart"

    if m.plottype == spectrogram_plot
        # Make axis
        subtitle *= " \u2502 Z " * (m.transform == identity ? "linear" : "log10")
        axin = Axis(m.fig[1,1]; yreversed=true,
            title, titlefont=:regular,
            subtitle,
            ylabel = "Time (s)"
        )

        axdd = Axis(m.fig[2,1]; yreversed=true,
            xlabel = "Frequency Offset (Hz)",
            ylabel = "Time (s)"
        )

        # Plot data
        heatmap!(axin, m.spectrogram)
        heatmap!(axdd, m.spectrogram_dd)

        # Plot freq_start to freq_end lines
        if m.loadedhitidx in axes(m.hits, 1)
            sfreq = m.hits.freq_start[m.loadedhitidx]
            efreq = m.hits.freq_end[m.loadedhitidx]
            stime = 0.0
            etime = m.fbh[:tsamp] * (m.fbh[:nsamps]-0) # should be -1, but for bug-compatability
            #push_line!(m.log, "$sfreq -> $efreq")
            lines!(axin, [0.0, (efreq-sfreq)*1e6], [stime, etime]; color=:red)
            lines!(axdd, [0.0, 0.0], [stime, etime]; color=:red)
        end
    elseif m.plottype == integrated_power_plot # Time integrated spectra
        # Make axis
        axin = Axis(m.fig[1,1];
            title, titlefont=:regular,
            subtitle,
            xautolimitmargin = (0,0),
            ylabel = "Integrated power (counts, linear)"
        )

        axdd = Axis(m.fig[2,1];
            xautolimitmargin = (0,0),
            xlabel = "Frequency Offset (Hz)",
            ylabel = "Integrated power (Z score)"
        )

        intpwr = dropdims(sum(m.spectrogram; dims=2); dims=2)
        intpwr_dd = dropdims(sum(m.spectrogram_dd; dims=2); dims=2)

        # Normalize intpwr_dd to Z score using stats of the outer 1/4 of
        # channels on each end
        q = length(intpwr_dd) ÷ 4
        u = (mean(@view intpwr_dd[1:q, :]) + mean(@view intpwr_dd[end-q+1:end, :])) / 2
        v = ( var(@view intpwr_dd[1:q, :]) +  var(@view intpwr_dd[end-q+1:end, :])) / 2
        s = sqrt(v)
        # Convert to Z score
        intpwr_dd .= (intpwr_dd .- u) ./ s

        # Plot data
        stairs!(axin, intpwr; step=:center)
        stairs!(axdd, intpwr_dd; step=:center)

        # Reset limits to match plots
        reset_limits!(axin)
        reset_limits!(axdd)
    else # FDR (detection plane)
        # Make axis
        ax = Axis(m.fig[1,1];
            title, titlefont=:regular,
            subtitle,
            xlabel = "Frequency Offset (Hz)",
            ylabel = "Drift Rate (Hz/s)"
        )

        # Plot data
        heatmap!(ax, m.fdr)

        # Plot crosshair
        vlines!([0.0]; color=:red)
        hlines!([dr]; color=:red)
    end

    # Create surface/screen and draw plot onto screen
    m.surf = CairoImageSurface(Matrix{RGB24}(undef, sz))
    conf = Makie.merge_screen_config(CairoMakie.ScreenConfig, Dict(:px_per_unit => 1))
    m.screen = CairoMakie.Screen(m.fig.scene, conf, m.surf)
    CairoMakie.cairo_draw(m.screen, m.fig.scene)

    # Create PixelImage and copy surface data to it
    m.img = PixelImage(area.width, area.height)
    map!(colorrgba, m.img.pixels, PermutedDimsArray(m.surf.data, (2,1)))
end

function update!(m::DatInspectorModel, evt::KeyEvent)
    #push_line!(m.log, string(evt))
    #push_line!(m.log, string(m.focused))

    @match (evt.key, evt.char, m.focused) begin
        (:escape, _, _) || (:char, 'q', _)    => (m.quit = true)
        (:char, 'l', _) || (:char, 'L', _)    => (m.showlog = !m.showlog)
        (:char, 'z', _) || (:char, 'Z', _)    => toggle_transform!(m)
        (:char, 's', _) || (:char, 'S', _)    => toggle_plottype!(m)
        (:tab, _, _)                          => focus_next!(m)
        (:backtab, _, _)                      => focus_prev!(m)
        (:enter, _, 1)                        => activate!(m)
        (:enter, _, 2)                        => loadhit!(m)
        (:backspace, _, _) || (:delete, _, _) => (m.cwd!="/" && chdir!(m, 1))
        _ => handle_key!(focused(m), evt)
    end
end

function loadhit!(m::DatInspectorModel)
    # If neither file nor header not hits there's nothing to load
    m.fbh5 === nothing && return
    m.fbh === nothing && return
    isempty(m.hits) && return

    hitidx = m.hitstable.columns[1].values[m.hitstable.selected]

    # Convenience variables for hits and FB header (and some FB header fields)
    hits = m.hits
    fbh = m.fbh
    foff = fbh[:foff]
    tsamp = fbh[:tsamp]
    nsamps = fbh[:nsamps]
    dfdt = fbh[:foff] / fbh[:tsamp] # (MHz/channel)/(s/sample)
    freqs = Filterbank.chanfreqs(fbh)
    times = range(0.0, step=tsamp, length=nsamps)

    # Get channel of freq_start for selected hit
    sfreq = hits.freq_start[hitidx]
    schan = findfirst(isapprox(sfreq; atol=abs(foff/2)), freqs)
    # If schan not found, give up
    if schan === nothing
        push_line!(m.log, "channel for freq $sfreq not found")
        return
    end

    # Compute drift channels
    driftrate = hits.Drift_Rate[hitidx]/1e6 # (MHz/s)
    driftrate_normalized = driftrate / dfdt # (channels/sample)
    # ndriftchans is absolute value of drift channels (always positive)
    # bliss uses nsamps rather than nsamps-1
    ndriftchans = abs(driftrate_normalized * (nsamps#=-1=#))
    # Use 5% of ndriftchans for one-sided npadding, but at least 25 channels
    npadding = max(25, 0.05*ndriftchans)
    # paddedchans is two-sided
    paddedchans = round(Int, 2*(ndriftchans + npadding))
    paddedchans = max(paddedchans, hits.Full_number_of_hits[hitidx]+50)
    # Make sure paddedchans is FFT-friendly
    paddedchans = nextprod((2,3,5), paddedchans)
    lochan = schan - paddedchans÷2
    hichan = lochan + paddedchans - 1
    paddedfreqs = (freqs[lochan:hichan] .- sfreq) .* 1e6
    #push_line!(m.log, "lochan:hichan = $(lochan:hichan)")
    #push_line!(m.log, "paddedfreqs = $paddedfreqs")

    inbuf, ddbuf, fdrbuf, ddws = getdedriftworkspace(Float32, paddedchans, nsamps, 201) # Is 201 enough/too many?
    loaddata!(inbuf, m.fbh5, fbh, lochan:hichan)
    normalized_rates = dedrift!(ddbuf, fdrbuf, ddws, inbuf, driftrate, dfdt)
    if m.transform != identity
        inbuf .= m.transform.(inbuf)
        ddbuf .= m.transform.(ddbuf)
    end
    m.spectrogram = DimArray(inbuf, (Dim{:FreqOffset}(paddedfreqs), Dim{:Time}(times)))
    m.spectrogram_dd = DimArray(ddbuf, (Dim{:FreqOffset}(paddedfreqs), Dim{:Time}(times)))
    m.fdr = DimArray(fdrbuf, (Dim{:FreqOffset}(paddedfreqs), Dim{:DriftRate}(normalized_rates.*dfdt.*1e6)))

    # Nuke surface to force redraw
    m.surf = CairoImageSurface(RGB24[;;])

    # Remember which hit we have loaded
    m.loadedhitidx = hitidx
end

function loaddata!(buf, h5::HDF5.File, ::Filterbank.Header, chans, times=:; pols=1)
    copyto!(buf, h5["data"][chans, pols, times])
end

function loaddata!(buf, io::IOStream, fbh::Filterbank.Header, chans, times=:; pols=1)
    fbd = mmap(io, fbh)
    copyto!(buf, @view fbd[chans, pols, times])
end

function view(m::DatInspectorModel, f::Frame)
    m.tick += 1
    buf = f.buffer

    # Render border block
    inner = render(Block(title="DatInspector"), f.area, buf)

    # Determine how many lines m.cwd takes
    cwd_para = Paragraph(m.cwd)
    cwd_lines = paragraph_line_count(cwd_para, inner.width)

    # Create layout
    # Two main rows
    rows = split_layout(Layout(Vertical, [Fixed(cwd_lines), Fill()]), inner)
    # Second row has two columns
    cols = split_layout(Layout(Horizontal, [Fill(), Fill()]), rows[2])

    # dirpane is full second column or shares with log pane
    logpane = nothing
    dirpane = cols[1]
    if m.showlog
        logpane, dirpane = split_layout(Layout(Vertical, [Max(6), Fill()]), cols[1])
    end

    # Second column of second row has two panes: plotpane and hitpane
    plotpane, hitpane = split_layout(Layout(Vertical, [Min(10), Fill()]), cols[2])

    # Current directory (row 1)
    render(cwd_para, rows[1], buf)

    # Row 2, Column 1

    # Log pane (for debugging)
    m.showlog && render(m.log, logpane, buf)

    # Directory listing SelectableList
    #m.filelist.block.border_style = tstyle(m.focused==1 ? :border_focus : :border)
    inner = render(Block(;
        title="Contents",
        border_style = tstyle(m.focused == 1 ? :border_focus : :border)
    ), dirpane, buf)
    render(m.filelist, inner, buf)

    # Row 2, Column 2

    # Plot pane
    inner = render(Block(title=label(m.plottype)), plotpane, buf)

    if inner.width >= 2 && inner.height >= 2 && length(m.spectrogram) > 0
        # Re-make the figure (make_fig! is no-op if size has not changed)
        make_fig!(m, inner)
        render(m.img, inner, f; tick=m.tick)
    end

    # Hit pane
    inner = render(Block(;
        title=basename(m.datname),
        border_style = tstyle(m.focused == 2 ? :border_focus : :border)
    ), hitpane, buf)
    isempty(m.hitstable.columns) || render(m.hitstable, inner, buf)

    # Esc to quit hint
    s = " Esc to quit "
    render(Paragraph(s),
        Rect(f.area.x+2, bottom(f.area), f.area.width+2+length(s)-1, 1), buf)
end

#---

function (@main)(args)
    model = DatInspectorModel(; cwd=get(args, 1, pwd()))
    app(model)
end

@compile_workload begin
    m = DatInspectorModel(; cwd=@__DIR__)
    update!(m, key(' '))
    update_filelist!(m, m.cwd, m.tick)
    chdir!(m) # ../
    m.filelist.selected = findfirst(i->i.content=="demogen/", m.filelist.items)
    activate!(m)
    m.filelist.selected = findfirst(i->i.content=="example.dat", m.filelist.items)
    activate!(m)
    make_fig!(m, Rect(1, 1, 80, 25)) # spectrogram_plot
    toggle_transform!(m)
    toggle_plottype!(m)
    make_fig!(m, Rect(1, 1, 80, 25)) # integrated_power_plot
    toggle_plottype!(m)
    make_fig!(m, Rect(1, 1, 80, 25)) # fdr_plot
end

end # module DatInspector
