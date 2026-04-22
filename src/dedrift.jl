# Helper functions for de-drifting spectrograms using
# FrequencyDriftRateTransforms

@memoize function getdedriftworkspace(T::Type, nf, nt)
    spectrogram = zeros(T, nf, nt)
    dedriftws = fftfdr_workspace(spectrogram)
    spectrogram, dedriftws, zeros(T, nf, nt)
end

function dedrift!(dst, dedriftws, spectrogram, rate, dfdt=1)
    # Load spectrogram into dedriftws
    fftfdr_workspace!(dedriftws, spectrogram)
    fdshift!(dst, dedriftws, rate/dfdt)
end
