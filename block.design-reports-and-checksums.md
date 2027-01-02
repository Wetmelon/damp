# Design reports and checksums

Writes a design report for review: each law's gains, limits, closed-loop poles, margins, and checksum as text that diffs well, and checks it against a committed copy. Computes the CRC-32 of a design's values in the scalar its Law deploys in, the same on the host and on the target: `law_crc`<T>(kRes).

Header <damp/analysis/design_report.hpp>, Header <damp/law_crc.hpp>, Category Stability margins

## Functions

- `analysis::write_report<T>(os, name, res, rest...);`: Writes one law's design report: what was designed, its deployed values, its checksum, and checks of the result made here rather than read from it.

```cpp
template<typename T, typename R, typename... Rest>
bool write_report(std::ostream& os, std::string_view name, const R& res, const Rest&... rest);
```

A product lists the laws it deploys in one host program built beside its SIL, a call each, and commits the program's output: a changed gain then shows up in review as a diff of that file.

```cpp
std::ostringstream report;
bool ok = analysis::write_report<float>(report, "balance", kLqg, kUpright, design::Require{.phase_margin = 30});
ok = analysis::write_report<float>(report, "notch", kNotch) && ok;
ok = analysis::matches_golden(report.str(), "product_report.txt", std::cerr) && ok;
return ok ? 0 : 1;
```

For each law it writes:

- the design call's family and kind, its status, its sample time, and its sizes;

- its checksum, `damp::law_crc`<T>(res), the value the firmware computes from the same design;

- its values as the Law holds them in `T`, under the names an engineer knows: a PID's gains, an LQ law's K and its target's maps, a filter's model and gains, an MPC's QP sizes and its unconstrained law, a filter's coefficients, an observer's bandwidth and gains, an MHE's window, a PLL's phase loop, each point of a schedule, each part of a composite (a cascade's two laws, or a law and its prefilter), and an explicit MPC's table with the MPC it solves;

- its limits and its operating point;

- with a plant, for a linear law (`design::pid`, pr, `lead_lag`, adrc, `smith_predictor`, `state_feedback`, or mpc): the closed loop's poles on that plant at the law's period, and its margins (`design::loop_margins`); without one, a filter's or an estimator's own poles;

- under the margins, the loop that they are of as matrices, to nine digits: the plant at the law's period, and the law from [`y_ref`; what it reads] to u. `tools/check_report.py` reads them from the file and checks the poles and the margins in python-control;

- with a function that gives the plant at each value of the scheduling variable, for a schedule: the same at each of its points, and halfway between each two, with the gains the law blends there on the plant there. An MPC's law switches designs instead: each of the two is checked where it gives way to the other, its `SwitchHysteresis` included. A table of filters has the error poles at the same places, without a plant. Each check holds the variable still: how fast it may move is for the simulation;

- a line per check, PASS or FAIL: the design succeeded, the poles are inside the stability boundary, the margins meet the Require given here, and the margins a design given a Require carries agree with the ones computed here.

A deployed value is written with as many significant digits as read back to the same number in `T` (`%.9g` for a float, `%.17g` for a double): the text is exact, and it diffs by value, where a hex-float would be exact but unreadable. A limit left out reads "unbounded". A pole or a margin, which the host computes at run time and may round differently in its last bits, is written to six significant digits. The order of the lines is fixed, and poles are sorted.

A family the report does not name yet is written with its status, sample time, and checksum.

| Argument | Meaning |
| --- | --- |
| `os` | Where to write. |
| `name` | The law's name in the product, the report's heading. |
| `res` | The design's result. |
| `rest` | Optional: the plant the law was designed on (a schedule's as a function of the scheduling variable), then `design::Require` and the design's `InputDelay`, `OutputDelay`, and `MeasurementFilter`. |

Returns: Whether every check passed.

Note

Compare with MATLAB®'s Simulink Report Generator, which writes a model's parameters to a document, and the IEC Certification Kit's checksums of a model and its generated code.

#### References

- "Research on gain scheduling" (Rugh and Shamma, 2000), on what a loop checked at frozen values of the variable shows

#### See also

- `damp::law_crc`, `design::loop_margins`, `analysis::matches_golden`

- `analysis::matches_golden(report, path, err);`: Compares a report with its committed copy at `path`, line by line, a carriage return at the end of a line ignored, and writes the lines that differ to `err`.

```cpp
bool matches_golden(const std::string& report, const std::string& path, std::ostream& err);
```

Run with `--write`, a product's report program rewrites its copy instead (`std::ofstream(path, std::ios::binary) << report;`): the diff of that file is what review reads.

| Argument | Meaning |
| --- | --- |
| `report` | The report, as `write_report` wrote it. |
| `path` | The committed copy. |
| `err` | Where to write the differences, at most twenty lines of them. |

Returns: Whether the two are the same.

- `law_crc<T>(res);`: Computes the CRC-32 of a design's values in `T`, the scalar its `Law<kRes, T>` deploys in, for firmware to report and a review to compare with the design report.

```cpp
template<typename T, typename R>
constexpr uint32_t law_crc(const R& res);
```

A constexpr design folds into the firmware as constants of the type, and this checksum names them: the same code computes it on the host, where `analysis::write_report` prints it beside the gains, and in the firmware's own build, where it is one constant.

```cpp
constexpr double kTs = 0.01; // [s]
constexpr auto kPi = design::pid(design::Parallel{.Kp = 2.0, .Ki = 5.0}, kTs);
static constinit Law<kPi, float> law;

constexpr uint32_t kPiCrc = damp::law_crc<float>(kPi); // one constant in flash
static_assert(kPiCrc == 0x7715BB86U);                  // the reviewed value: a changed gain fails the build
```

Report it at boot, or pin it with a `static_assert` as above: either ties the binary to the design report a reviewer signed off. It is computed from the design, not read back from flash, so it is not an integrity check of the memory the constants sit in.

#### The bytes it covers

The result converted to `T`, `kRes.as<T>()` (a result with margins converts to the result alone), each member in declaration order, nested structs depth first. Each value gives:

- a floating-point number: its IEEE 754 bit pattern in its own type, 4 bytes for a `float` and 8 for a `double`;

- a matrix or a vector: its rows and its columns, each 4 bytes, then its entries row by row;

- a complex number: its real part, then its imaginary part;

- an array: its elements in order;

- any other scalar, an index, a count, a flag, or an enumeration: its value, 4 bytes;

- a part the design leaves out: nothing.

A class whose members are private gives them, in declaration order, from `law_values()`.

Every multi-byte field is little-endian, whatever the machine's order, so a big-endian target computes the same value. The checksum is CRC-32/ISO-HDLC, zlib's `crc32`: the reflected polynomial 0xEDB88320, initial value and final xor 0xFFFFFFFF, check value 0xCBF43926.

The bytes are every number of the result, so they cover what the design's `Law` is built from: its gains, its limits, its period, its point, and its model, and also what the design reports beside them (a Riccati solution, the poles). The constants a `Law` folds (a PID's Kᵢ·T_s, an LQ law's folded target) are computed from these by Damp's code, so the checksum names them for a given version of Damp.

| Argument | Meaning |
| --- | --- |
| `res` | The design's result. |

Returns: The CRC-32 of its values in `T`.

#### References

- "A Painless Guide to CRC Error Detection Algorithms" (Williams, 1993), the reflected, table-driven CRC

#### See also

- `analysis::write_report`, which prints it with the design's gains, poles, and margins
