using Tachikoma, Match, Tables
using DelimitedFiles, StructArrays
#using SeticoreCapnp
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

@kwdef mutable struct TUIApp <: Model
    quit::Bool = false
    tick::Int = 0

    cwd::String = ENV["HOME"]
    hits::StructArray{DatNamedTuple} = emptyhits()

    datname::String = ""
    fbh5name::String = ""

    filelist::SelectableList = SelectableList(lsdir(cwd))
    hitstable::DataTable = DataTable(DataColumn[])
    hitdropdown::DropDown = DropDown(String[])
    log::ScrollPane = ScrollPane(String[]; following=true, block=Block(title="Log"))

    focused::Int = 1 # 1 = file list, 2 = drop down
end

should_quit(m::TUIApp) = m.quit

#---
# Utility/helper functions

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

function update_filelist!(m::TUIApp, dir::AbstractString, tick=0)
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
        DataColumn("SNR", m.hits.Drift_Rate),
        DataColumn("Coarse", m.hits.Coarse_Channel_Number),
        DataColumn("Fine", m.hits.Index)
    ]; selected=1)
end

function chdir!(m::TUIApp, idx = m.filelist.selected)
    entry = m.filelist.items[idx].content
    olddir = basename(m.cwd)
    newdir = normpath(m.cwd, entry)
    if newdir != "/" && endswith(newdir, "/")
        newdir = chop(newdir)
    end
    if isdir(newdir)
            update_filelist!(m, newdir, m.tick)
        try
            if m.cwd != "/" && idx == 1
                m.filelist.selected = findfirst(i->i.content == olddir*"/", m.filelist.items)
            end
            m.cwd = newdir
        catch e
            #push_line!(m.log, string(e))
        end
    end
end

function activate!(m::TUIApp)
    idx = m.filelist.selected
    entry = m.filelist.items[idx].content
    path = normpath(m.cwd, entry)
    if isdir(path)
        chdir!(m)
    elseif endswith(path, ".dat") && isfile(path) 
        m.datname, m.fbh5name, m.hits = loaddat(path)
        #m.hitdropdown = DropDown("Hit " .* string.(m.hits.Top_Hit_Number))
        make_hitstable!(m)
    end
end

function loaddat(datname)
    open(datname) do io
        readline(io)
        fbh5name = last(split(readline(io); limit=4))
        dat = readdlm(io; comments=true)
        nts = DatNamedTuple.(eachrow([axes(dat,1) dat]))
        hits = StructArray(nts)
        hits.Index .+= 1
        hits.Coarse_Channel_Number .+= 1
        (; datname, fbh5name, hits)
    end
end

function update!(m::TUIApp, evt::KeyEvent)
    push_line!(m.log, string(evt))
    push_line!(m.log, string(m.focused))
    push_line!(m.log, string(m.filelist.focused) * " " * string(m.hitdropdown.focused))

    @match (evt.key, evt.char, m.focused) begin
        (:escape, _, _) || (:char, 'q', _)    => (m.quit = true)
        (:tab, _, _)                          => focus_next!(m)
        (:backtab, _, _)                      => focus_prev!(m)
        (:enter, _, 1)                        => activate!(m)
        (:backspace, _, _) || (:delete, _, _) => (m.cwd!="/" && chdir!(m, 1))
        #_ => handle_key!(m.focusring, evt)
        _ => handle_key!(focused(m), evt)
    end
end

function view(m::TUIApp, f::Frame)
    m.tick += 1
    buf = f.buffer

    # Render border block
    inner = render(Block(title="TUIApp"), f.area, buf)

    cwd_para = Paragraph(m.cwd)
    cwd_lines = paragraph_line_count(cwd_para, inner.width)

    # Create layout
    # Two main rows
    rows = split_layout(Layout(Vertical, [Fixed(cwd_lines), Fill()]), inner)
    # Second row has two columns
    cols = split_layout(Layout(Horizontal, [Fill(), Fill()]), rows[2])
    # Second column of second row has two panes: hitpane and logpane
    hitpane, logpane = split_layout(Layout(Vertical, [Fill(), Fill()]), cols[2])

    # Current directory (row 1)
    render(cwd_para, rows[1], buf)

    # Directory listing SelectableList (col 1)
    #m.filelist.block.border_style = tstyle(m.focused==1 ? :border_focus : :border)
    inner = render(Block(;
        title="Contents",
        border_style = tstyle(m.focused == 1 ? :border_focus : :border) 
    ), cols[1], buf)
    render(m.filelist, inner, buf)

    # DataTable (col 2)
    inner = render(Block(title=basename(m.datname)), hitpane, buf)
    #=
    c = Container([m.hitdropdown, make_hittable(m)],
            Layout(Vertical, [Fixed(1), Fill()]),
            Block(title=basename(m.datname))
    )
    =#
    inner = render(Block(;
        title=basename(m.datname),
        border_style = tstyle(m.focused == 2 ? :border_focus : :border) 
    ), hitpane, buf)
    isempty(m.hitstable.columns) || render(m.hitstable, inner, buf)
    render(m.log, logpane, buf)

    # Status bar pinned to the bottom edge of the terminal
    render(StatusBar(
        left=[Span(" tick=$(m.tick)")],
        right=[Span("Esc to quit ")]
    ), Rect(f.area.x+2, bottom(f.area), f.area.width-4, 1), buf)
end 

#---

tuiapp = TUIApp()
app(tuiapp)
