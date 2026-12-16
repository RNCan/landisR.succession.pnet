# 0.0.0.9053

- Accept signed nonnegative 32-bit community and ecoregion map codes for R table construction; preserve HEAD74 for byte maps and use private PNET32 for wide maps. Linear/order-based community serialization.

# 0.0.0.9052

- Reuse projected cohort keys and avoid sorting the pre-event cohort table for receipts. Optional nested disturbance phase profiling.

# landisR.succession.pnet 0.0.0.9051

- ARCH07A2: shared native services and/or boundary coupling updates; see qualification report.

# 0.0.0.9050

- ARCH07A: share ordered Ward traversal / regeneration eligibility; keep model-specific arithmetic, gates and RNG order.

# landisR.succession.pnet 0.0.0.9048

- ARCH0304 candidate: Boundary recruitment gates and explicit species-level strict/facultative serotiny with local or kernel arrivals from ordered Fire.

# landisR.succession.pnet 0.0.0.9047

- Delegate disturbance dispatch to Core. Declare receiver capabilities. Add opt-in CSR projection receipts per native commit, without changing historical default journals. No native kernel changes.

# landisR.succession.pnet 0.0.0.9046 (ARCH02A candidate)

- Use Core transaction and preparation services; add flat-list disturbance_effects while retaining legacy nested adapters.
- Dynamic qualification pending.

# landisR.succession.pnet 0.0.0.9045 (v108, v109 release candidate)

- Default persistent native coupling, file-backed initial configuration and direct CSR equality checks. No storage argument is required for normal use.
- Portable directory saves via `pnet_succession_save()` and `pnet_succession_load()`. Local boundary files remain immutable and are not automatically deleted.
- Cumulative compact cohort, catalogue, establishment and spatial storage; bounded checkpoint IO.
- Windows v108 Core-only qualification passed on 256 to 65,536 active cells. At 65,536 cells, median peak working set was 543.94 MiB versus 838.01 MiB for v107 on the same host; median CPU time was 127.06 versus 145.31 seconds. Two repeats each.
- Full real-disturbance requalification, long-run tests and R CMD check are pending. The v109 release bundle changes documentation and dependency declaration, not the qualified numerical implementation.

# landisR.succession.pnet 0.0.0.9043

- Shorten the qualification work path; rename local forwarding header; retain Apache license in inst/licenses. Preserve -ffp-contract=off.

# landisR.succession.pnet 0.0.0.9042 (v94.1 candidate)

- Expose the 51 bundled historical generic parameters via `pnet_succession_defaults()`.
- Allow omission of `generic_defaults` in the table builder without changing explicit or imported inputs.
- Add tests of default profile, overrides and identical generated inputs. R qualification pending. Native sources unchanged.

# landisR.succession.pnet 0.0.0.9041 (v94 API candidate)

- Add seven standard `pnet_succession_*` entry points and a Core S3 initialization method.
- Accept R-defined landscape and parameter tables through the existing qualified native reader; retain pointer-free initial configurations.
- Preserve the complete imported species traits and normalize ecoregion map codes while retaining names.
- Retain all previous exports and native sources. The new R interfaces are pending Windows qualification.

# landisR.succession.pnet 0.0.0.9040 (release candidate)

- Update the user guide and help topics to the scope qualified in v92.
- Add a small self-contained 16-cell, 20-year demonstration and automated checkpoint/restart smoke test.
- Clarify native disturbance ordering, PlantOnly, persistent exclusions, manual reactivation, and the historical Biomass Harvest reporting anomaly.
- Clarify monothread default and optional projection-only OpenMP.
- Add explicit namespace import for the already used `stats::setNames` binding.
- Add braces and line breaks to resolve misleading-indentation warnings without changing control flow. Standalone benchmark executables before and after are byte-identical in the native test environment; full Rcpp check pending.

# 0.0.0.9039 (v92 qualified)

- Cumulative deterministic physiological caching, indexed lookups, reduced copies, checkpoint restoration optimization and optional parallel projection.
- Ten autonomous historical comparisons: 2,563,140 exact fields; seven Windows qualification blocks pass; three dispersion modes covered.
- On the 16,384-cell Ward benchmark: 29.67 s median vs 618.91 s median historical C# on the same host. No new C# execution in v92.
- Repeated Harvest visits within a step remain unsupported.

## 0.0.0.9044 (v107 experimental)

- Lightweight grid/time checks instead of full physiological tables.
- Opt-in file-backed and persistent coupled boundary storage; raw remains the default.
- Native session cache is consumed before mutation, with immutable boundary files for rollback and branching.
- Direct file checkpoint API and optional phase profiling.
- Rcpp/Windows and integrated disturbance qualification pending.
