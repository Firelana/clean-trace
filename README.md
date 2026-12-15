<h1 align="center">Clean Trace</h1>

<p align="center"><strong>Turn a fuzzy PNG into an SVG you can actually edit.</strong><br>
Trace logos, icons, and illustrations right in your browser.</p>

<p align="center">
  <img alt="Runs offline" src="https://img.shields.io/badge/browser-offline-8498ff?style=flat-square">
  <img alt="Editable SVG export" src="https://img.shields.io/badge/export-editable%20SVG-b4ef75?style=flat-square">
  <a href="LICENSE"><img alt="GPL version 2" src="https://img.shields.io/badge/license-GPL%20v2-8498ff?style=flat-square"></a>
</p>

<p align="center"><a href="#try-it"><strong>Try it</strong></a> · <a href="#zoom-in">See the comparison</a></p>

![Clean Trace showing a split view of the original mountain badge and its traced SVG, with tracing controls on the right](docs/clean-trace-ui.webp)

## Zoom in

Look at the hair strands, the little highlights in the eyes, and the soft shading. Those details give the illustration its expression and make it a good test for a tracer.

| Original JPG | Traced SVG |
| :---: | :---: |
| <img src="docs/illustration-original.jpg" width="360" alt="Original raster illustration with gray hair and soft shading"> | <img src="docs/illustration-traced.svg" width="360" alt="SVG trace of the same illustration"> |

The mountain badge in the UI screenshot took **1.3 seconds** to convert, well under a minute. Bigger or more complex images can take longer.


## What makes it worth using?

- **Save the little stuff.** A separate detail pass helps preserve dots and hairlines that can get swallowed by bigger shapes.
- **Choose how clean you want it.** Adjust detail, smoothness, and colour count, then drag the comparison slider to see what changed.
- **Check the actual paths.** Switch to **Outlines** to see the anchor points before you export an editable SVG.
- **Keep your artwork on your device.** The app runs in your browser and works offline.

Logos, icons, and flat illustrations are a good place to start. Tiny text and heavily compressed images can still lose detail.

## Try it

With Node.js installed, run this from the repository root.

```sh
node build.js
```

Open `dist/clean-trace.html` in your browser, drop in an image, and hit **Download SVG** when it looks right. The build uses Node's standard library.

**More updates are coming very soon.** If a trace eats an important detail, [open an issue](https://github.com/Firelana/clean-trace/issues) with an example you can share.

## Source and license

The [interface](src/ui.html) handles previews and controls. The [tracing engine](src/engine.js) handles colour segmentation, tracing, and SVG export.

Clean Trace uses [Potrace](https://potrace.sourceforge.net/) by Peter Selinger and the [JavaScript port](https://github.com/kilobtye/potrace) by kilobtye. See the [third-party notices](THIRD_PARTY_NOTICES.md) and [GPL v2 license](LICENSE).
