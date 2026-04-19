# setigen2dat.jl
#
# Read metadata from an FBH5+setigen HDF5 file and output a .dat file that
# reflects the injected signal metadata (as if they were detected hits).

module Setigen2Dat

using Blio, HDF5, Printf, SETIDatFiles

function setigen2dat(fbh5name, datname)
    h5open(fbh5name) do h5
        # Make sure we have setigen metadata
        haskey(h5, "setigen/n_inject") || error("setigen metadata not detected")

        # Get FBH5 metadata
        fbh = Filterbank.Header(h5)

        fch1 = fbh[:fch1] # MHz
        foff = fbh[:foff] # MHz
        obs_length = fbh[:tsamp] * fbh[:nsamps]

        # Load setigen metadata
        sg = h5["setigen"]
        driftrate = sg["drift_rate"][]
        maxdr = maximum(abs, driftrate)
        snr = sg["zscore"][]
        freq_start = sg["start_frequency"][]
        freq_end = freq_start .+ driftrate .* obs_length ./ 1e6
        freq_mid = (freq_start .+ freq_end) ./ 2
        sigwidth = sg["signal_width"][]

        # If no nfpc in fbh, then assume nfpc is "infinite"
        nfpc = get(fbh, :nfpc, typemax(Int))
        schans = round.(Int, (freq_start .- fch1) ./ foff)
        cfchans = divrem.(schans, nfpc)
        cchan0 = first.(cfchans)
        fchan0 = last.(cfchans)

        # Create DAT header
        dathdr = DatFileHeader(
            fbh5name, # fbh5name::String
            fbh[:source_name],
            fbh[:tstart],
            fbh[:src_raj],
            fbh[:src_dej],
            fbh[:tsamp],
            fbh[:foff], # MHz
            maxdr,
            fbh[:nsamps]
        )

        # Create hits
        dathits = map(axes(driftrate,1), driftrate, snr, freq_mid, fchan0,
            freq_start, freq_end, cchan0, sigwidth
        ) do i, dr, z, f, cf, fs, fe, cc, sw
            # Index and Coarse_Channel_Number are 1-based in DatFileHit
            DatFileHit(i, dr, z, f, f, cf+1, fs, fe, 0.0, 0.0, cc+1, sw)
        end

        # Create DAT file
        writedat(datname, dathdr, dathits)
    end
end

function setigen2dat(fbh5name)
    if isfile(fbh5name)
        dir = dirname(fbh5name)
        stem = replace(basename(fbh5name), r"\.(h5|hdf|hdf5|fbh5)$"=>"")
        datname = joinpath(dir, stem * ".dat")
        setigen2dat(fbh5name, datname)
    else
        @info "$fbh5name is not a file"
    end
end

function (@main)(args)
    if isempty(args)
        println("usage: setigen2dat SETIGEN.H5 [...]")
    else
        foreach(setigen2dat, args)
    end
end

end # module Setigen2Dat
