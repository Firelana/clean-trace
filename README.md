# Clean Trace: PNG/JPG to SVG

A browser-based raster-to-vector converter built as a final-year software development project. It traces image regions into editable SVG paths and handles small features, such as dots and thin lines, separately where possible.

## Try it locally

1. Install Node.js if it is not already available.
2. Run `node build.js` from the repository root.
3. Open `dist/clean-trace.html` in a browser, choose a PNG or JPG, and export the result as an SVG.

No npm install, server, API key, or environment variables are required. Images are processed in the browser.

## What I wanted to improve

A small dot or hairline can disappear when the main tracing pass merges it into a larger region. Clean Trace separates suitable small features before the main pass and traces them on their own. This is still a prototype: tiny text, sharp little shapes, and heavily compressed images can lose detail.

## Source

- `src/ui.html`: browser interface.
- `src/engine.js`: colour segmentation, tracing, and SVG export.
- `src/vendor/potrace_headless.js`: adapted JavaScript port of Potrace.
- `build.js`: packages the source into one offline HTML file.

The tracing engine incorporates [Potrace](https://potrace.sourceforge.net/) by Peter Selinger and the [JavaScript port](https://github.com/kilobtye/potrace) by kilobtye. Upstream notices are retained in the source.

This project is released under the GNU General Public License, version 2. See [LICENSE](LICENSE).
