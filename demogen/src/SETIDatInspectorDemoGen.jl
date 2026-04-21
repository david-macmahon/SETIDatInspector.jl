module SETIDatInspectorDemoGen

using HDF5, Blio, SETIDatFiles, Distributions

export make_example_files

"""
    kmean_gamma(k, μ) -> Gamma

Return Gamma distribution for sum of `k` squares with mean `µ`.
"""
function kmean_gamma(k, μ)
    shape = k/2
    scale = 2 * μ / k
    Gamma(shape, scale)
end

"""
Create simple example FBH5 and DAT files for use with `datinspector`.

The FBH5 file is very small.  The spectrogram contains 10 time samples and
128 channels.  The frequency resoltion is 1 Hz/channel and the time
resoltution is 1 s/sample.  It looks like this:

```
        4                         9
        1                         0
 1 ...ooXooooooooooo...oooooooooooXoo... 1
 2 ...oooXoooooooooo...ooooooooooXooo... 2
 3 ...ooooXooooooooo...oooooooooXoooo... 3
 4 ...oooooXoooooooo...ooooooooXooooo... 4
 5 ...ooooooXooooooo...oooooooXoooooo... 5
 6 ...oooooooXoooooo...ooooooXooooooo... 6
 7 ...ooooooooXooooo...oooooXoooooooo... 7
 8 ...oooooooooXoooo...ooooXooooooooo... 8
 9 ...ooooooooooXooo...oooXoooooooooo... 9
10 ...oooooooooooXoo...ooXooooooooooo... 10
                 5       8
                 0       1
```

where `o` is a background pixel and `X` is a signal pixel.  The background
values are drawn from a Gamma distribution with a chosen mean (we choose
10,000) and corresponding to the number of squares that were summed into each
value.  Because we have chosen to make the samples at the Nyquist rate, the
number of squares summed in each sample is 4.  The X samples are background
samples that have a signal that is a chosen SNR times the standard deviation
of the Gamma distribution.  We choose an SNR value of 15.

The `...` represent additional background pixels to space the signals away
from the edges and each other.  The signals appear in the first spectrum at
channels 41 and 90 and have a drift reate of 1 Hz/s and -1 Hz/s.
"""
function make_example_files(outdir=pwd())
    # Parameters
    SOURCE_NAME = "EXAMPLE-1"
    FCH1 = 1000.0
    FOFF = 1e-6 # Mhz
    TSAMP = 1.0 # s
    MEAN = 1e5
    SNR = 15.0
    NCHANS = 128
    NSAMPS = 10
    FILESTEM = "example"
    MAXDR = 1.0

    C1 = 41
    C2 = 90

    k = 4e6 * FOFF * TSAMP

    fbh5name = joinpath(outdir, FILESTEM * ".h5")
    datname = joinpath(outdir, FILESTEM * ".dat")

    # Create Gamma distribution for our data parameters
    G = kmean_gamma(k, MEAN)

    # Compute signal power
    sigpwr = Float32(SNR * std(G))

    # Create data array

    # Start filterbank data with background noise everywhere
    fbd = Float32.(rand(G, NCHANS, NSAMPS))

    # Add signal to filterbank data
    for t = 1:10
        fbd[C1+t-1, t] += sigpwr
        fbd[C2-t+1, t] += sigpwr
    end

    # Create FBH5 file

    # Create header
    fbh = Filterbank.Header((;
        az_start     = 0.0,
        data_type    = 1,
        fch1         = FCH1,
        foff         = FOFF,
        machine_id   = 20,
        nbits        = 32,
        nchans       = NCHANS,
        nifs         = 1,
        source_name  = SOURCE_NAME,
        src_dej      = 12.4038,
        src_raj      = 17.2112,
        telescope_id = 6,
        tsamp        = TSAMP,
        tstart       = 59046.9,
        za_start     = 0.0
    ))

    # Create file
    h5open(fbh5name, "w") do h5
        # For blimpy compatability
        write_attribute(h5, "CLASS", "FILTERBANK")
        write_attribute(h5, "VERSION", "1.0")

        # Create `data` dataset
        size = (fbh[:nchans], fbh[:nifs], NSAMPS)
        data = create_dataset(h5, "data", Float32, size)
        write_dataset(data, datatype(fbd), fbd)

        # Write fbh as attributes of `data` datset
        write_attribute(data, fbh)
    end

    # Create DAT file

    hdr = DatFileHeader(
        basename(fbh5name), fbh[:source_name],
        fbh[:tstart], fbh[:src_raj], fbh[:src_dej],
        fbh[:tsamp], fbh[:foff], MAXDR, NSAMPS
    )

    drift_rate = [1.0, -1.0]
    freq_start = FCH1 .+ ([C1, C2] .- 1) .* FOFF
    # TODO replicate NSAMPS vs NSAMPS-1 bug??? (latter is correct)
    freq_end = freq_start .+ drift_rate/1e6 .* ((NSAMPS-1)*TSAMP)
    freq_mid = (freq_start .+ freq_end) ./ 2
    index = [C1, C2]
    cchan = [1, 1]
    sigwidth = 1

    hits = DatFileHit.(
        1:2, drift_rate, SNR, freq_mid, freq_mid, index,
        freq_start, freq_end, 0.0, 0.0, cchan, sigwidth
    )

    writedat(datname, hdr, hits)
end

(@main)(_) = make_example_files(get(arga, 1, pwd()))

end # module SETIDatInspectorDemoGen
