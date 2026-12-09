// Builds the single-file offline app: dist/clean-trace.html
const fs = require('fs');
const path = require('path');
const src = p => fs.readFileSync(path.join(__dirname, 'src', p), 'utf8');
let html = src('ui.html');
const pot = src('vendor/potrace_headless.js'), eng = src('engine.js');
if (/<\/script/i.test(pot + eng)) throw new Error('engine source must not contain </script');
html = html.replace('/*__POTRACE__*/', () => pot).replace('/*__ENGINE__*/', () => eng);
fs.mkdirSync(path.join(__dirname, 'dist'), { recursive: true });
fs.writeFileSync(path.join(__dirname, 'dist', 'clean-trace.html'), html);
console.log('dist/clean-trace.html', (html.length / 1024).toFixed(1) + ' KB');
