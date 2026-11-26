Third-party software in the Fiber Browser (browser version)

Compiled into fiberbrowser_reader.wasm (licences in this folder):
  nanalogue            nanalogue.txt              (BAM modification parsing; Sathish Thiyagarajan, DNA Replication Lab)
  nanalogue-seqlib     nanalogue-seqlib.txt, hts-sys.txt
  HTSlib               htslib.txt
  htscodecs            htscodecs.txt
  zlib                 zlib.txt
  WASI libc (Zig)      wasi-LICENSE*.txt, cloudlibc.txt, musl.txt

Adapted into worker.js:
  nanalogue-webassembly  nanalogue-webassembly.txt (file-reading layer)

Loaded at run time from cdn.jsdelivr.net (not redistributed here):
  Pyodide 0.27.7 (MPL-2.0)            https://github.com/pyodide/pyodide/blob/main/LICENSE
  NumPy (BSD-3-Clause)                https://github.com/numpy/numpy/blob/main/LICENSE.txt
  SciPy (BSD-3-Clause)                https://github.com/scipy/scipy/blob/main/LICENSE.txt
  @bjorn3/browser_wasi_shim 0.4.2     browser-wasi-shim-MIT.txt, browser-wasi-shim-APACHE.txt
