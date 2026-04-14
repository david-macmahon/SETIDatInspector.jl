# setigen2dat.jl
#
# Read metadata from an FBH5+setigen HDF5 file and output a .dat file that
# reflects the injected signal metadata (as if they were detected hits).

module Setigen2Dat

using Blio, HDF5, Printf

function setigen2dat(fbh5name, datname)
    h5open(fbh5name) do h5
        # Make sure we have setigen metadata
        haskey(h5, "setigen/n_inject") || error("setigen metadata not detected")

        # Get FBH5 metadata
        fbh = Filterbank.Header(h5)
        src = fbh[:source_name]
        mjd = fbh[:tstart]
        ra = fbh[:src_raj]
        dec = fbh[:src_dej]
        fch1 = fbh[:fch1] # MHz
        foff = fbh[:foff] # MHz
        tsamp = fbh[:tsamp]
        nsamps = fbh[:nsamps]
        obs_length = tsamp * nsamps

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
        cchan = first.(cfchans)
        fchan = last.(cfchans)

        # Output dat file
        open(datname, "w") do io
            # Separator line
            println(io, "# -------------------------- o --------------------------")

            # FBH5 name line
            print(io, "# File ID: ")
            println(io, basename(fbh5name))
            
            # Separator line
            println(io, "# -------------------------- o --------------------------")

            # Source line
            print(io, "# Source: ")
            println(io, src)

            # MJD/RA/Dec line
            print(io, "# MJD: ", mjd, "\t")
            print(io, "RA: ", ra, "\t")
            println(io, "DEC: ", dec)

            # DELTAF/DELTAT/MAX_DR/OBSLENGTH line
            print(io, "# DELTAT: ", tsamp, "\t")
            print(io, "DELTAF(Hz): ", foff*1e6, "\t")
            print(io, "max_drift_rate: ", maxdr, "\t")
            println(io, "obs_length: ", obs_length, "\t")

            # Header lines
            println(io, "# --------------------------")
            print(io, "# Top_Hit_#\tDrift_Rate\tSNR\tUncorrected_Frequency\t")
            print(io, "Corrected_Frequency\tIndex\tfreq_start\tfreq_end\t")
            println(io, "SEFD\tSEFD_freq\tCoarse_Channel_Number\tFull_number_of_hits")
            println(io, "# --------------------------")
            # Data table
            foreach(axes(driftrate,1), driftrate, snr, freq_mid, fchan,
                freq_start, freq_end, cchan, sigwidth
            ) do i, dr, z, f, cf, fs, fe, cc, sw
                # Top_Hit_#
                @printf io "%06d\t" i
                # Drift_Rate
                @printf io "%.6f\t" dr
                # SNR
                @printf io "%.6f\t" z
                # Uncorrected_Frequency\t")
                @printf io "%.6f\t" f
                # Corrected_Frequency
                @printf io "%.6f\t" f
                # Index (fine chan withing coarse chan)
                @printf io "%d\t" cf
                # freq_start
                @printf io "%.6f\t" fs
                # freq_end
                @printf io "%.6f\t" fe
                # SEFD
                print(io, "0.0\t")
                # SEFD_freq
                print(io, "0.000000\t")
                # Coarse_Channel_Number
                @printf io "%d\t" cc
                # Full_number_of_hits
                @printf io "%d" sw
                println(io)
            end
        end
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
