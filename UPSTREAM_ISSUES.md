# Possible defects in the Fortran LFRic atmosphere model

Possible problems in the original Fortran `lfric_atm` (LFRic core, LFRic apps, UM, JULES, UKCA), found while
porting it to C++. They are collected here to be passed to the Met Office **anonymously**, so this file names no
person, account or machine. Keep it that way when adding entries.

The port copies the Fortran's behaviour exactly, including these issues, so that it stays bit for bit. An entry
here is a note about the Fortran, not a change to the port.

Each entry gives:
- where the issue is, in the source tree at the commits pinned in `ATM_PLAN.md`;
- what happens;
- the evidence;
- what is not yet verified;
- a status: **Confirmed** (shown by a run or a clear reading of the code, with the effect demonstrated),
  **Likely** (the code clearly does it, but the effect hasn't been shown), or **Unconfirmed** (may be an artefact
  of the porting tools).

---

## 1. UKCA's 10 m wind speed is computed only when XIOS output is on (Likely)

**Where:** `applications/lfric_atm/algorithm/bl_imp_alg_mod.x90`, around lines 456–505. The field starts at zero in
`init_surface_fields_alg_mod.x90`, around line 169.

**What happens:**
- The block that makes `wspd10m` from the 10 m winds (`map_physics_winds`, then `sqrt(u10m**2 + v10m**2)`) says it
  is "needed for coupling and ukca". Its own condition covers `glomap_mode_ukca`, `glomap_mode_dust_and_clim` and
  `l_esm_couple`.
- But the block is nested inside `if (use_xios_io .and. outer == outer_iterations)`.
- `init_surface_fields_alg` sets `wspd10m` to 0.
- So with XIOS output off, UKCA (`aerosol_ukca_alg`, which passes `wspd10m` to UKCA as `u_scalar_10m`) and the
  coupler both see a 10 m wind speed of zero every step.
- A scientific input therefore depends on an I/O setting.

**Evidence:** the nesting of the `if` blocks at the lines above, and the use of `wspd10m` in `aerosol_ukca_alg_mod.x90`
(around line 798). UKCA passes it on to `ukca_emiss_ctl`.

**Not verified:**
- The Fortran has not been run with XIOS off to show a difference.
- In the case tested here (`glomap_mode='dust_and_clim'`, dust from JULES), UKCA's outputs were the same with the
  wind at zero. That suggests dust-only runs don't use it, and that the effect falls on wind-driven emissions with
  `glomap_mode='ukca'` (sea salt, marine DMS) and on coupled runs. That hasn't been checked.

**Suggested fix:** compute `wspd10m` (and `u10m`, `v10m`) outside the `use_xios_io` condition whenever UKCA or
coupling needs it.

---

## 2. A value that looks unset in jules_exp's stencil dofmap (Unconfirmed)

**Where:** the stencil dofmap passed to the `jules_exp` kernel (`jules_exp_alg`), in the case `glob-gal10-glomap`.

**What happens:** in the Fortran's argument capture, some stencil dofmap entries are 2141192192 where the port has 0.
The value looks like memory that was never set.

**Not verified:** the capture tool may be reading past the part of the stencil the kernel uses, in which case this
is an artefact of the tooling, not a defect. Check the stencil's declared size against what was captured before
reporting.

---

## How to add an entry

When a Fortran problem turns up during porting, add it here straight away with the fields above, even if it is
only suspected. Mark how sure you are, and leave out anything that identifies who found it.
