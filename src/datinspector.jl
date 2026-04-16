module DatInspector

using Tachikoma, Match
using DelimitedFiles, StructArrays
using HDF5, H5Zbitshuffle, Blio, Dates
using DimensionalData
using CairoMakie
using CairoMakie.Cairo: CairoImageSurface, CairoSurfaceImage
using CairoMakie.Colors
using Tachikoma: Fixed, Rect, bottom
@tachikoma_app

#---
# Model

# Add an idx field that is index of Hit within .dat file.  Top_Hit_Number is not
# guaranteed to be the same.
const DatNamedTuple = @NamedTuple begin
    idx::Int
    Top_Hit_Number::Int
    Drift_Rate::Float64
    SNR::Float64
    Uncorrected_Frequency::Float64
    Corrected_Frequency::Float64
    Index::Int
    freq_start::Float64
    freq_end::Float64
    SEFD::Float64
    SEFD_freq::Float64
    Coarse_Channel_Number::Int
    Full_number_of_hits::Int
end

function emptyhits()
    hits = StructArray([DatNamedTuple(zero.(fieldtypes(DatNamedTuple)))])
    empty!(hits)
    hits
end

@kwdef mutable struct DatInspectorModel <: Model
    quit::Bool = false
    tick::Int = 0
    showlog::Bool = false

    cwd::String = cwd()
    hits::StructArray{DatNamedTuple} = emptyhits()

    datname::String = ""
    fbh5name::String = ""
    fbh5::Union{Nothing,HDF5.File,IO} = nothing
    fbh::Union{Nothing,Filterbank.Header} = nothing

    # Spectrogram around hit
    loadedhitidx = 0 # 0 means no spectrogram
    spectrogram::AbstractMatrix{Float32} = Float32[;;]

    # Plotting related things

    # CairoMakie objects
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
end

should_quit(m::DatInspectorModel) = m.quit

#---
# Utility/helper functions

mjd2datetime(mjd) = julian2datetime(mjd + 2_400_000.5)

colorrgb(rgb24) = ColorRGB(((rgb24.color .>> (16, 8, 0)) .% UInt8)...)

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

#=
function make_list(d::AbstractString, tick=0)
    list_items = lsdir(d)

    SelectableList(list_items;
        selected=1,
        block=Block(title="Contents",
            #border_style=tstyle(:border),
            #title_style=tstyle(:title)
        ),
        #highlight_style=tstyle(:accent, bold=true),
        tick=tick,
    )
end
=#

function make_hittable(m)
    if isempty(m.hits)
        return DataTable(DataColumn[])
    end

    # Get index of selected hit
    hitidx = m.hitdropdown.selected
    DataTable([
        DataColumn("Field", string.([keys(components(m.hits))...])),
        DataColumn("Value", string.([values(m.hits[hitidx])...]))
    ])
end

function update_hitstable!(m)
    hitstable = m.hitstable
    hitstable.columns = [
        DataColumn("Idx", m.hits.idx),
        DataColumn("Freq (MHz)", m.hits.freq_start),
        DataColumn("DR (Hz/s)", m.hits.Drift_Rate),
        DataColumn("SNR", m.hits.Drift_Rate),
        DataColumn("Coarse", m.hits.Coarse_Channel_Number),
        DataColumn("Fine", m.hits.Index)
    ]
    hitstable.selected = 1
    hitstable
end

function make_hitstable!(m)
    m.hitstable = DataTable([
        DataColumn("Idx", m.hits.idx),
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
    open(datname) do io
        readline(io) # separator
        fnameline = readline(io)
        readline(io) # separator
        readline(io) # src
        readline(io) # mjd/ra/dec
        paramsline = readline(io) # params
        dat = readdlm(io; comments=true)

        fbh5name = last(split(fnameline; limit=4))
        obslength = something(tryparse(Float64, last(split(paramsline))), 1.0)

        nts = DatNamedTuple.(eachrow([axes(dat,1) dat]))
        hits = StructArray(nts)
        # Convert indices to 1-based
        hits.Index .+= 1
        hits.Coarse_Channel_Number .+= 1

        # Seticore saves same frequency for freq_start and freq_end so if
        # all hits have the same value for freq_start and freq_end, we
        # recompute the freq_end values based on freq_start, Drift_Rate, and
        # observation length.
        if all(Iterators.map(==, hits.freq_start, hits.freq_end))
            hits.freq_end .= hits.freq_start .+ hits.Drift_Rate/1e6 * obslength
        end

        (; datname, fbh5name, hits)
    end
end

function update!(m::DatInspectorModel, evt::KeyEvent)
    #push_line!(m.log, string(evt))
    #push_line!(m.log, string(m.focused))
    #push_line!(m.log, string(m.filelist.focused) * " " * string(m.hitdropdown.focused))

    @match (evt.key, evt.char, m.focused) begin
        (:escape, _, _) || (:char, 'q', _)    => (m.quit = true)
        (:char, 'l', _) || (:char, 'L', _)    => (m.showlog = !m.showlog)
        (:tab, _, _)                          => focus_next!(m)
        (:backtab, _, _)                      => focus_prev!(m)
        (:enter, _, 1)                        => activate!(m)
        (:enter, _, 2)                        => loadhit!(m)
        (:backspace, _, _) || (:delete, _, _) => (m.cwd!="/" && chdir!(m, 1))
        #_ => handle_key!(m.focusring, evt)
        _ => handle_key!(focused(m), evt)
    end
end

function loadhit!(m::DatInspectorModel)
    # If neither file nor header there's nothing to load
    m.fbh5 === nothing && return
    m.fbh === nothing && return

    hitidx = m.hitstable.columns[1].values[m.hitstable.selected]

    # Convenience variables for hits, FB header, and FB header fields
    hits = m.hits
    fbh = m.fbh
    foff = fbh[:foff]
    tsamp = fbh[:tsamp]
    nsamps = fbh[:nsamps]
    dfdt = fbh[:foff] / fbh[:tsamp] # (MHz/channel)/(s/sample)
    freqs = Filterbank.chanfreqs(fbh)
    times = range(0.0, step=tsamp, length=nsamps)

    # Get mid channel of hit from frequency information.
    #
    # bliss puts the "middle" frequency in Uncorrected_Frequency, but seticore
    # puts the same frequency (freq_start) in all frequency fields so we have
    # compute our own middle frequency from freq_start and freq_end.  For
    # seticore .dat files, we have re-computed freq_end when loading the file.
    midfreq = (hits.freq_start[hitidx] + hits.freq_end[hitidx]) / 2 # "middle" frequency

    # midfreq from dat file is rounded to nearest Hz so search for first fine
    # channel within half a fine channel of midfreq.
    midchan = findfirst(isapprox(midfreq; atol=abs(foff/2)), freqs)
    # If midchan not found, give up
    if midchan === nothing
        push_line!(m.log, "midchan for freq $midfreq not found")
        return
    end

    # Compute drift channels
    driftrate = hits.Drift_Rate[hitidx]/1e6 # (MHz/s)
    driftrate_normalized = driftrate / dfdt # (channels/sample)
    # ndriftchans is absolute value of drift channels (always positive)
    # bliss uses nsamps rather than nsamps-1
    ndriftchans = abs(driftrate_normalized * (nsamps#=-1=#))
    # Use 10% of ndriftchans for npadding, but at least 50 channels
    npadding = max(50, 0.1*ndriftchans)
    paddedchans = round(Int, ndriftchans + npadding)
    paddedchans = max(paddedchans, hits.Full_number_of_hits[hitidx]+50)
    lochan = midchan - paddedchans÷2
    hichan = midchan + paddedchans÷2
    paddedfreqs = (freqs[lochan:hichan] .- hits.freq_start[hitidx]) .* 1e6
    #push_line!(m.log, "lochan:hichan = $(lochan:hichan)")
    #push_line!(m.log, "paddedfreqs = $paddedfreqs")

    # TODO memoize spectrogram arrays
    buf = Matrix{Float32}(undef, length(lochan:hichan), nsamps)
    loaddata!(buf, m.fbh5, fbh, lochan:hichan)
    m.spectrogram = DimArray(buf, (Dim{:FreqOffset}(paddedfreqs), Dim{:Time}(times)))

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
    inner = render(Block(title="Hit spectrogram"), plotpane, buf)

    if inner.width >= 2 && inner.height >= 2 && length(m.spectrogram) > 0
        # Determine pixel size of inner area
        sz = Tachikoma._pixelimage_pixel_dims(inner.width, inner.height)
        if sz != size(m.surf.data)
            # TODO memoize all size related objects stored in model here

            # Collect hit metadata
            hitidx = m.loadedhitidx
            dr = m.hits.Drift_Rate[hitidx]
            snr =  m.hits.SNR[hitidx]
            fstart = m.hits.freq_start[hitidx]
            src = m.fbh[:source_name]
            tstart = mjd2datetime(m.fbh[:tstart])

            # Make figure and axis
            m.fig = Figure(; size=sz)
            ax = Axis(m.fig[1,1]; yreversed=true,
                title="$src \u2502 $tstart \u2502 Hit $hitidx", titlefont=:regular,
                subtitle="DR $dr \u2502 SNR $snr \u2502 Freq $fstart",
                xlabel = "Frequency Offset (Hz)",
                ylabel = "Time (s)"
            )

            # Plot data
            heatmap!(ax, m.spectrogram)

            # Plot freq_start to freq_end line
            if m.loadedhitidx in axes(m.hits, 1)
                sfreq = m.hits.freq_start[m.loadedhitidx]
                efreq = m.hits.freq_end[m.loadedhitidx]
                stime = 0.0
                etime = m.fbh[:tsamp] * (m.fbh[:nsamps]-0)
                lines!(ax, [0.0, (efreq-sfreq)*1e6], [stime, etime]; color=:red)
            end

            # Create surface/screen and draw plot onto screen
            m.surf = CairoImageSurface(Matrix{RGB24}(undef, sz))
            conf = Makie.merge_screen_config(CairoMakie.ScreenConfig, Dict(:px_per_unit => 1))
            m.screen = CairoMakie.Screen(m.fig.scene, conf, m.surf)
            CairoMakie.cairo_draw(m.screen, m.fig.scene)

            # Create PixelImage and copy surface data to it
            m.img = PixelImage(inner.width, inner.height)
            map!(colorrgb, m.img.pixels, PermutedDimsArray(m.surf.data, (2,1)))
        end

        render(m.img, inner, f; tick=m.tick)
    end

    # Hit pane
    inner = render(Block(;
        title=basename(m.datname),
        border_style = tstyle(m.focused == 2 ? :border_focus : :border)
    ), hitpane, buf)
    isempty(m.hitstable.columns) || render(m.hitstable, inner, buf)

    # Status bar pinned to the bottom edge of the terminal
    render(StatusBar(
        left=[Span(" tick=$(m.tick) m.filelist.sleceted=$(m.filelist.selected)")],
        right=[Span("Esc to quit ")]
    ), Rect(f.area.x+2, bottom(f.area), f.area.width-4, 1), buf)
end

#---

function (@main)(args)
    model = DatInspectorModel(; cwd=get(args, 1, pwd()))
    app(model)
end

end # module DatInspector