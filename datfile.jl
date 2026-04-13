using DelimitedFiles, StructArrays, Printf, AstroAngles

"""
    DatfileHeader

Structure for dat file header metadata.  Where possible, field names mirror
Filterbank names.
- `tstart` is MJD
- `src_raj` is in hours
- `src_dej` is in degrees
- `tsamp` is in seconds
- `foff` is in MHz (but in file it is Hz!)
- `maxdr` is in Hz/s
"""
struct DatfileHeader
    fbh5name::String
    source_name::String
    tstart::Float64
    src_raj::Float64
    src_dej::Float64
    tsamp::Float64
    foff::Float64
    maxdr::Float64
    nsamps::Int
end

"""
    DatfileHit

Structure for a hit from a dat file.  Field names mirror dat file names.
`Index` and `Coarse_Channel_Number` are 1-based, but in file they are 0-based.
"""
struct DatfileHit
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

DatfileHit(v::AbstractVector) = DatfileHit(v...)

function readdat(io::IO)
    # Read header
    readline(io) # separator
    fnameline = readline(io)
    readline(io) # separator
    srcline = readline(io) # src
    mjdradecline = readline(io) # mjd/ra/dec
    paramsline = readline(io) # params
    readline(io) # separator
    readline(io) # field names
    readline(io) # separator

    # Parse fname line
    fnameline = replace(fnameline, ":"=>" "; count=1)
    fnameline = replace(fnameline, r"\s+$"=>"") # trim trailing whitespace
    fbh5name = last(split(fnameline, r"\s+"; limit=4))
    
    # Parse source line
    srcline = replace(srcline, ":"=>" "; count=1)
    src = last(split(srcline, r"\s+"; limit=3))

    # Parse MJD/RA/Dec line
    mjdradecline = replace(mjdradecline, r"(MJD|RA|DEC):"=>s"\1 ")
    words = split(mjdradecline, r"\s+")
    mjd = length(words) < 3 ? 51544.0 :
        something(tryparse(Float64, words[3]), 51544.0)
    ra = length(words) < 5 ? 0.0 :
        try
            hms2ha(words[5])
        catch
            0.0
        end
    dec = length(words) < 7 ? 0.0 :
        try
            dms2deg(words[7])
        catch
            0.0
        end

    # Parse DELTAF/DELTAT/MAX_DR/OBSLENGTH line
    paramsline = replace(paramsline, ":"=>" ")
    words = split(paramsline, r"\s+")
    tsamp  = length(words) < 3 ? 1.0 : something(tryparse(Float64, words[3]), 1.0)
    foff   = length(words) < 5 ? 1.0 : something(tryparse(Float64, words[5]), 1.0)/1e6 # Store as MHz
    maxdr  = length(words) < 7 ? 0.0 : something(tryparse(Float64, words[7]), 0.0)
    obslen = length(words) < 9 ? 1.0 : something(tryparse(Float64, words[9]), 1.0)
    nsamps = round(Int, obslen/tsamp)

    hdr = DatfileHeader(
        fbh5name,
        src,
        mjd,
        ra,
        dec,
        tsamp,
        foff,
        maxdr,
        nsamps
    )

    # Read data (if any)
    dat = eof(io) ? DatfileHit[] : DatfileHit.(eachrow(readdlm(io; comments=false)))

    # Create StructArray
    hits = StructArray(dat)

    # Convert indices to 1-based
    hits.Index .+= 1
    hits.Coarse_Channel_Number .+= 1

    # Seticore saves same frequency for freq_start and freq_end so if
    # all hits have the same value for freq_start and freq_end, we
    # recompute the freq_end values based on freq_start, Drift_Rate, and
    # observation length.
    if all(Iterators.map(==, hits.freq_start, hits.freq_end))
        obslength = hdr.tsamp * hdr.nsamps
        hits.freq_end .= hits.freq_start .+ hits.Drift_Rate/1e6 * obslength
    end

    (; hdr, hits)
end

function readdat(datname::AbstractString)
    #(; datname, open(readdat, datname)...)
    open(readdat, datname)
end

function writedat(io, hdr, hits)
    # Separator line
    println(io, "# -------------------------- o --------------------------")

    # FBH5 name line
    print(io, "# File ID: ")
    println(io, hdr.fbh5name)
    
    # Separator line
    println(io, "# -------------------------- o --------------------------")

    # Source line
    print(io, "# Source: ")
    println(io, hdr.source_name)

    # MJD/RA/Dec line
    print(io, "# MJD: ", hdr.tstart, "\t")
    print(io, "RA: ", hdr.src_raj, "\t")
    println(io, "DEC: ", hdr.src_dej)

    # DELTAF/DELTAT/MAX_DR/OBSLENGTH line
    print(io, "# DELTAT: ", hdr.tsamp, "\t")
    print(io, "DELTAF(Hz): ", hdr.foff*1e6, "\t") # Write as Hz
    print(io, "max_drift_rate: ", hdr.maxdr, "\t")
    println(io, "obs_length: ", hdr.tsamp*hdr.nsamps)

    # Header lines
    println(io, "# --------------------------")
    print(io, "# Top_Hit_#\tDrift_Rate\tSNR\tUncorrected_Frequency\t")
    print(io, "Corrected_Frequency\tIndex\tfreq_start\tfreq_end\t")
    println(io, "SEFD\tSEFD_freq\tCoarse_Channel_Number\tFull_number_of_hits")
    println(io, "# --------------------------")

    # Data table
    for hit in hits
        @printf io "%06d\t" hit.Top_Hit_Number
        @printf io "%.6f\t" hit.Drift_Rate
        @printf io "%.6f\t" hit.SNR
        @printf io "%.6f\t" hit.Uncorrected_Frequency
        @printf io "%.6f\t" hit.Corrected_Frequency
        @printf io "%d\t"   (hit.Index-1) # Write as 0-based
        @printf io "%.6f\t" hit.freq_start
        @printf io "%.6f\t" hit.freq_end
        @printf io "%.1f\t" hit.SEFD
        @printf io "%.6f\t" hit.SEFD_freq
        @printf io "%d\t"   (hit.Coarse_Channel_Number-1) # Write as 0-based
        @printf io "%d"     hit.Full_number_of_hits
        println(io)
    end
end

function writedat(datname::AbstractString, hdr, hits)
    # Output dat file
    open(datname, "w") do io
        writedat(io, hdr, hits)
    end
end

