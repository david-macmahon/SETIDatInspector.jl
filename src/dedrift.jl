# Helper functions for de-drifting spectrograms using
# FrequencyDriftRateTransforms

@memoize function getdedriftworkspace(T::Type, nf, nt, nr)
    spectrogram = zeros(T, nf, nt)
    dedrifted = zeros(T, nf, nt)
    fdr = zeros(T, nf, nr)
    dedriftws = fftfdr_workspace(spectrogram)
    spectrogram, dedrifted, fdr, dedriftws
end

function dedrift!(dedrifted, fdr, dedriftws, spectrogram, rate, dfdt=1)
    nf, nt = size(spectrogram)
    nr = size(fdr, 2)
    # Drift rate step size (normalized)
    δrn = 1/(nt-1)
    # Normalized drift rate of hit
    rnhit = rate/dfdt
    rn1 = rnhit - (nr÷2)*δrn
    normalized_rates = range(rn1; step=δrn, length=nr)
    # Load spectrogram into dedriftws
    fftfdr_workspace!(dedriftws, spectrogram)
    fdshift!(dedrifted, dedriftws, rate/dfdt)
    fftfdr!(fdr, dedriftws, normalized_rates)
    # Return normalized_rates
    normalized_rates
end
