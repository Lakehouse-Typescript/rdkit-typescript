import { spawn } from "node:child_process";
import { once } from "node:events";
import { mkdtemp, readFile, rm } from "node:fs/promises";
import { createServer } from "node:http";
import { createRequire } from "node:module";
import { tmpdir } from "node:os";
import { join } from "node:path";

const require = createRequire(import.meta.url);
const page = `<!doctype html><meta charset="utf-8">
<script src="/rdkit.js"></script>
<body><script type="module">
try {
  const {initRDKit,writeSdf} = await import("/dist/index.js");
  const rd = await initRDKit({loader:window.initRDKitModule,wasmUrl:"/engine.wasm"});
  const records = [...rd.readSmiles("OCC ethanol\\nCCC propane")];
  const hits = rd.library(records).substructure("CO");
  const m = hits[0].record.molecule;
  const xml = new DOMParser().parseFromString(m.toSVG({highlight:hits[0].matches}), "image/svg+xml");
  const copy = [...rd.readSdf(writeSdf(records))][0].molecule;
  if (m.formula!=="C2H6O" || m.smiles!=="CCO" || m.descriptors().heavyAtoms!==3 ||
      hits.length!==1 || !xml.querySelector("svg ellipse") ||
      copy.fingerprint().similarity(m.fingerprint())!==1) throw new Error("Unexpected browser result");
  await fetch("/pass");
} catch (error) {
  await fetch("/fail?message="+encodeURIComponent(error.stack ?? error));
}
</script>`;

const profile = await mkdtemp(join(tmpdir(), "rdkit-browser-"));
const server = createServer(async (req, res) => {
  const { pathname, searchParams } = new URL(req.url, "http://localhost");
  if (pathname === "/pass" || pathname === "/fail") {
    res.writeHead(204).end();
    server.emit("result", pathname === "/pass" ? null : new Error(searchParams.get("message")));
    return;
  }
  if (pathname === "/") {
    res.writeHead(200, { "Content-Type": "text/html" }).end(page);
    return;
  }
  let file,
    type = "text/javascript";
  if (pathname === "/rdkit.js") file = require.resolve("@rdkit/rdkit");
  else if (pathname === "/engine.wasm") {
    file = require.resolve("@rdkit/rdkit/RDKit_minimal.wasm");
    type = "application/wasm";
  } else if (/^\/dist\/[a-z]+\.js$/.test(pathname)) file = new URL(".." + pathname, import.meta.url);
  else {
    res.writeHead(404).end();
    return;
  }
  try {
    const bytes = await readFile(file);
    res.writeHead(200, { "Content-Type": type }).end(bytes);
  } catch (error) {
    res.writeHead(500).end();
    server.emit("result", error);
  }
});

let chrome;
try {
  server.listen(0, "127.0.0.1");
  await once(server, "listening");
  const result = once(server, "result", { signal: AbortSignal.timeout(30000) });
  chrome = spawn(
    process.env.CHROME ?? "google-chrome",
    [
      "--headless",
      "--disable-gpu",
      "--no-first-run",
      "--disable-background-networking",
      "--user-data-dir=" + profile,
      "http://127.0.0.1:" + server.address().port + "/",
    ],
    { stdio: ["ignore", "ignore", "pipe"] },
  );
  let log = "";
  chrome.stderr.on("data", (chunk) => {
    log += chunk;
  });
  chrome.on("error", (error) => server.emit("result", error));
  chrome.on("exit", (code) => server.emit("result", new Error("Chrome exited (" + code + ") " + log)));
  const [error] = await result;
  if (error) throw error;
  console.log(
    "Chrome passed module loading, molecule analysis, SMARTS, SVG highlights, SDF and similarity.",
  );
} finally {
  if (chrome?.pid && chrome.exitCode === null && chrome.signalCode === null) {
    chrome.kill();
    await once(chrome, "exit");
  }
  server.close();
  server.closeAllConnections();
  await rm(profile, { recursive: true, force: true, maxRetries: 5 });
}
