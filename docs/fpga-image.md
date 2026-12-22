# Building and validating the FPGA image

How to build `ReLev/fpga/automata.hw.xclbin`, check it, and why images from
older kernel sources must not be used. For running an image you already have,
see the [README](../README.md#run-on-the-fpga).

## Check the device is present

```bash
source /opt/xilinx/xrt/setup.sh
xbutil examine
```

Look for your U280 under `Devices present` with `Device Ready: Yes`. The JNI
code opens XRT device index `0`; if the U280 is not device 0, change the index
in `ReLev/fpga/host/relev_jni.cpp` and rebuild.

## Build

A prebuilt `.xclbin` is intentionally not distributed, because FPGA images are
platform-specific. You need Vitis 2023.2 (the version the kernel was verified
with), XRT, and the U280 platform package
`xilinx_u280_gen3x16_xdma_1_202211_1` under `/opt/xilinx/platforms`.

```bash
source /tools/Xilinx/Vitis/2023.2/settings64.sh
source /opt/xilinx/xrt/setup.sh
export JAVA_HOME=/path/to/jdk

make -C ReLev/fpga automata   # HLS compile  -> automata.hw.xo      (about 4 minutes)
make -C ReLev/fpga xclbin     # link/P&R     -> automata.hw.xclbin  (about 3 hours)
make -C ReLev/fpga jni        # JNI adapter  -> librelev_jni.so     (seconds)
make -C ReLev/fpga host       # standalone host.exe, used for validation
```

The link step is long, so run the image build detached so that it survives
your terminal:

```bash
cd ReLev/fpga
nohup make automata xclbin > build.log 2>&1 &
```

Progress is in `build.log` and under `all_logs/hw/`. The link step reports six
numbered tasks; on a 32-core machine they took 43 min (linking the kernel to
the platform), 7 min (logic optimization), 71 min (placement), 33 min (routing)
and 19 min (bitstream). The build is finished when `build.log` ends with
`Total elapsed time` for the link step and `automata.hw.xclbin` exists. Check
the frequency the kernel clock (`ulp_ucs_aclk_kernel_00`, listed first)
achieved:

```bash
grep 'Achieved Freq' ReLev/fpga/automata.hw.xclbin.info   # 286.3 MHz, then 500 MHz
```

The platform's maximum is 300 MHz. The current kernel, whose automata take one
clock per symbol, closed timing at 286.3 MHz in the build this was written
from; v++ then lowers the kernel clock to that value by itself and the image
is correct, just proportionally slower than at 300 MHz. The earlier kernel
(1.8 clocks per symbol, `make FLAT=0`) reached the full 300 MHz
but is still about 1.6 times slower overall.

To rebuild from scratch, run `make -C ReLev/fpga cleanall` first; otherwise
`make` rebuilds only what is older than the kernel sources.

After the compile step you can confirm the kernel was not hit by the
miscompile described under [Image compatibility](#image-compatibility) before spending three hours on the link:

```bash
grep -E "configuring|32'd128" ReLev/fpga/all_builds/hw/automata.hw/krnl_automata/krnl_automata/solution/syn/verilog/krnl_automata_mark_input_packets.v
```

A correct build has a `configuring` register and the only use of `32'd128` is
the line that clears it (`packetcounter... != 32'd128`). If instead a packet
counter compared with `== 32'd128` decides whether a packet is data, stop and
fix the source.

If your installed U280 platform lives at a different path than the Makefile
assumes, pass it explicitly:

```bash
make -C ReLev/fpga \
  DEVICE=/opt/xilinx/platforms/<installed-u280-platform>/<platform>.xpfm \
  automata xclbin
```

## Validate a new image

Check every newly built image on the card before trusting a genome run. Use a
small input (the mitochondrial chromosome is ideal; any run creates
`<genome>_split/chrM.txt`) and call the kernel three times without
reprogramming, changing the edit distance in the middle:

```bash
cd ReLev/fpga
for ed in 6 0 6; do
  timeout 120 ./host.exe automata.hw.xclbin ../../genome/hg38_only_chrs_split/chrM.txt ../../sgRNAs.txt $ed \
    | grep -c '^Match'
done
```

| Result | Meaning |
| --- | --- |
| Three counts printed within seconds; the first and third are equal and the second is much smaller | Correct: the image reconfigures on every call. |
| Three equal counts | The image ignores reconfiguration after its first call (kernel without resets). |
| `timeout` kills the first run at `Running Kernel` | The image hangs (see [Image compatibility](#image-compatibility)). |

A hung kernel stays hung until the device is reprogrammed, and XRT does not
reprogram when asked to load the image that is already loaded. Load any other
image once (for example by running `host.exe` with it) before testing again.

## Image compatibility

The kernel must be built from the current
`ReLev/fpga/krnl_automata.cpp`. Two earlier generations of image exist and
neither is safe:

| Image built from | Behaviour |
| --- | --- |
| Kernel without per-invocation resets | Runs, but only reads the guides and edit distance on the **first call after the device is programmed**. Later calls silently reuse that first configuration and report positions with a running offset. Correct only if every call uses the same guides and edit distance. |
| Kernel with resets written as `packetcounter < NUM_AUTOMATA` | **Hangs** on any real input and never returns a candidate. |

The hang is a Vitis HLS 2023.2 miscompile, not a design fault: once the
packet counter is reset per call, HLS turns the test `packetcounter < 128`
into `packetcounter == 128`. Packet 128 (the first data packet) is handled
correctly, every later packet is marked as configuration for a group that
does not exist, and the end-of-input marker is swallowed. The current source
tracks the configuration window with an explicit flag, which HLS compiles
correctly. See [Validate a new image](#validate-a-new-image) for a
two-minute check that tells the three behaviours apart.

Images from those generations also took about two days to build. The current
automaton source keeps each automaton's state in two bit-vectors instead of
328 separate members, which cuts the HLS compile from about 50 hours to under
4 minutes without changing the matching logic.

## Constraints

- **Platform:** The Makefile and connectivity configuration target an Alveo
  U280 using HBM. An `.xclbin` built here cannot run on another card.
  Supporting another card requires changing `DEVICE`, adapting
  `ReLev/fpga/HBM_connectivity.cfg` for that card's memory resources, and
  rebuilding the kernel and bitstream.
- **Guide count:** exactly 128 non-empty guide lines.
- **Edit distance:** thresholds 0 through 6 only.
- **PAM is fixed in hardware.** ReLev reads the first 20 symbols of every guide
  and stores a `TGG` suffix in the pattern buffer. Independently of that stored
  suffix, the FPGA automaton hard-codes the SpCas9 PAM as `[ACGT]GG`. A
  reference-genome `N` does **not** satisfy this wildcard and is not accepted by
  the automaton's mismatch predicates. Another PAM requires changing the ReLev
  host/kernel configuration and rebuilding.
- **Execution model:** AutoFFinder creates forward and reverse-complement
  chromosome files and invokes the FPGA once per chromosome and strand.
