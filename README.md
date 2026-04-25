# SETIDatInspector.jl

Julia apps for working with SETI DAT files.

- `datinspector` for inspecting DAT files produced by [turboSETI], [seticore],
and [bliss].
- `setgen2dat` for extracting [setigen] injected signal information from an FBH5
  (Filterbank HDF5) file to a DAT file.  Inclusion of injected signal
  information is not yet a standard setigen feature and must be done separately.

[turboSETI]: https://github.com/UCBerkeleySETI/turbo_seti
[seticore]: https://github.com/lacker/seticore
[bliss]: https://github.com/UCBerkeleySETI/bliss
[setigen]: https://github.com/bbrzycki/setigen

## Installation

Julia apps were first supported in Julia 1.12, so ensure you are using Julia
1.12 or newer.

To install these apps, run:

```sh
julia -e 'import Pkg; Pkg.Apps.add(url="https://github.com/david-macmahon/SETIDatInspector.jl", rev="v0.1.1")'
```

This will install the apps and their dependencies and create scripts in the
`~/.julia/bin` directory, which you may want to consider adding to your `PATH`
(e.g. in `.bashrc` or `.zshrc`).

## Apps

### `datinspector`

The `datinspector` app will start a textual user interface (TUI) that allows
you to navigate the filesystem and select DAT files.  Upon selection, the
DAT file will be read and the hits in the DAT file will be shown in a
table in the lower right.  Pressing `<TAB>` will switch focus between the file
system pane on the left and the hit pane in the lower right.  When the hit pane
has focus, the arrow keys can be used to select a hit.  Pressing `<enter>` will
load the spectrogram of the hit and display two heatmaps of the spectrogram and
in the upper right: the original spectrogram and the spectrogram de-drifted
according to the hit's drift rate.

Pressing 's' will cycle between spectrogram heatmaps (normal and de-drifted),
integrated power line plots (normal and de-drifted), and a frequency vs drift
rate (FDR) detection plane heatmap.

When displaying a spectrogram, the 'z' key may be used to toggle between linear
and log scaling of the Z axis.

The integrated de-drifted power spectrum is converted to a Z score scale using
the mean and standard deviation of the two outer quarters of the integrated
de-drifted power spectrum.  The Z score is essentially a signal-to-noise ratio,
but the values shown here often do not match the `SNR` values reported in the
DAT file for various reasons.  For example, different tools have different ways
of computing the noise floor and different tools account for high drift rate
signals drifting across multiple channels in a single time step (aka "frequency
smearing") in various ways.  This tool uses a very local noise floor calculation
(as described above) and takes no special measures to account for frequency
smearing.

The FDR plot has a red cross-hair at the frequency and drift rate of the hit as
reported in the DAT file.

#### Requirements

For this to work, the following requirements must be met:

1. You must use a terminal program that supports sixel graphics or kitty
   graphics.  One such terminal program is `ghostty`.
2. The DAT file's `File ID` header field must specify the name of the FBH5 file
   in which the hits were found.  Some tools un-helpfully output the DAT file
   name in that field.  Such DAT files will require editing.
3. The FBH5 file must live in the same directory as the DAT file.  Symbolic
   links can be used if necessary to avoid unnecessary file copies.

### `setgen2dat`

Some FBH5 files containing `setigen` injected signals contain a `setigen` HDF5
group which contains datasets describing the parameters of the injected
signals.  `setigen2dat` will extract this metadata along with some standard
FBH5 metadata and output a DAT file corresponding to this metadata.  This allows
`datinspector` to be used to inspect the `setigen` injected signals.
