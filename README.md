# SETIDatInspector.jl

Julia apps for working with `.dat` files.

- `datinspector` for inspecting `.dat` files produced by [turboSETI],
  [seticore], and [bliss].
- `setgen2dat` for extracting [setigen] injected signal information from an FBH5
  (Filterbank HDF5) file to a `.dat` file.  Inclusion of injected signal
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
julia -e 'import Pkg; Pkg.Apps.add(url="https://github.com/david-macmahon/SETIDatInspector.jl", rev="v0.0.2")'
```

This will install the apps and their dependencies and create scripts in the
`~/.julia/bin` directory, which you may want to consider adding to your `PATH`
(e.g. in `.bashrc` or `.zshrc`).

## Apps

### `datinspector`

The `datinspector` app will start a textual user interface (TUI) that allows
you to navigate the filesystem and select `.dat` files.  Upon selection, the
`.dat` file will be read and the hits in the `.dat` file will be shown in a
table in the lower right.  Pressing `<TAB>` will switch focus between the file
system pane on the left and the hit pane in the lower right.  When the hit pane
has focus, the arrow keys can be used to select a hit.  Pressing `<enter>` will
load the spectrogram of the hit and display a heatmap of it in the upper left.
The 'z' key may be used to toggle between linear and log scaling of the Z axis.

For this to work, the following requirements must be met:

1. You must use a terminal program that supports sixel graphics or kitty
   graphics.  One such terminal program is `ghostty`.
2. The `.dat` file's `File ID` header field must specify the name of the FBH5
   file in which the hits were found.  Some tools un-helpfully output the
   `.dat` file name in that field and will require editing.
3. The FBH5 file must live in the same directory as the `.dat` file.  Symbolic
   links can be used if necessary to avoid unnecessary file copies.

### `setgen2dat`

Some FBH5 files containing `setigen` injected signals contain a `setigen` HDF5
group which contains datasets describing the parameters of the injected
signals.  `setigen2dat` will extract this metadata along with some standard
FBH5 metadata and output a `.dat` file corresponding to this metadata.  This
allows `datinspector` to be used to inspect the `setigen` injected signals.
