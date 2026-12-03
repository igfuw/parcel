#!/usr/bin/env python
import numpy as np
from libcloudphxx import lgrngn
from parcel_common import lognormal, sum_of_lognormals, _Chem_g_id, _Chem_a_id, _stats


def _lnrd_range(n_of_lnrd):
  """Width of the ln(rd) range in which n(ln(rd)) exceeds a fixed fraction of its maximum.
  For a single lognormal mode it is proportional to ln(gstdev), independent of the fraction."""
  lnrd = np.linspace(np.log(1e-14), np.log(1e-3), 10000) # same search bounds as in libcloudph++
  n = np.array([n_of_lnrd(x) for x in lnrd])
  if not n.max() > 0:
    # e.g. a mode so narrow that it falls between the grid points; libcloudph++ cannot resolve it either
    raise ValueError("aerosol size distribution is zero at all probed radii (mode too narrow?)")
  above = np.nonzero(n >= n.max() * 1e-10)[0]
  return max(above[-1] - above[0], 1) * (lnrd[1] - lnrd[0])


def _split_sd_conc(n_of_lnrds, sd_conc):
  """Split the total sd_conc between distributions proportionally to their ln(rd) ranges,
  like libcloudph++ did when sd_conc was common to all distributions."""
  if sd_conc < len(n_of_lnrds):
    raise ValueError("sd_conc smaller than the number of aerosol distributions, each distribution needs at least one SD")
  rngs = [_lnrd_range(f) for f in n_of_lnrds]
  # largest remainder method, so that the counts sum up to sd_conc
  quotas = [r / sum(rngs) * sd_conc for r in rngs]
  cnts = [int(q) for q in quotas]
  for i in sorted(range(len(quotas)), key=lambda i: cnts[i] - quotas[i])[:sd_conc - sum(cnts)]:
    cnts[i] += 1
  # each distribution gets at least one SD, taken from the one that has the most
  for i in range(len(cnts)):
    if cnts[i] == 0:
      cnts[cnts.index(max(cnts))] -= 1
      cnts[i] = 1
  return cnts


def _micro_init(aerosol, opts, state):
  """Initialize the lagrangian microphysics scheme"""

  # lagrangian scheme options
  opts_init = lgrngn.opts_init_t()
  for opt in ["dt", "chem_rho", "sstp_cond","ice_switch","time_dep_ice_nucl"]:
    setattr(opts_init, opt, opts[opt])
  if opts["rng_seed"] is not None:
      opts_init.rng_seed = int(opts["rng_seed"])

  opts_init.th_dry = True
  opts_init.const_p = False

  # read in the initial aerosol size distribution
  keys, n_of_lnrds = [], []
  for name, dct in aerosol.items(): # loop over kappas
    lognormals = []
    for i in range(len(dct["mean_r"])):
      lognormals.append(lognormal(dct["mean_r"][i], dct["gstdev"][i], dct["n_tot"][i]))
    keys.append((float(dct["kappa"]), float(dct["sol_frac"])))
    n_of_lnrds.append(sum_of_lognormals(lognormals))
  # the number of SDs is defined per distribution: (kappa, soluble_fraction, sd_conc, sd_const_multi)
  sd_concs = _split_sd_conc(n_of_lnrds, opts["sd_conc"])
  opts_init.dry_distros = {key + (sd_conc, 0) : fun for key, sd_conc, fun in zip(keys, sd_concs, n_of_lnrds)}
  opts_init.n_sd_max = sum(sd_concs)

  # better resolution for the SD tail
  if opts["large_tail"]:
      opts_init.sd_conc_large_tail = 1
      opts_init.n_sd_max = int(1e6)  # some more space for the tail SDs

  # switch off sedimentation and collisions
  opts_init.sedi_switch = False
  opts_init.coal_switch = False

  # switching on chemistry if either dissolving, dissociation or reactions are chosen
  opts_init.chem_switch = False
  if opts["chem_dsl"] or opts["chem_dsc"] or opts["chem_rct"]:
    opts_init.chem_switch = True
    opts_init.sstp_chem = opts["sstp_chem"]

  # initialisation
  micro = lgrngn.factory(lgrngn.backend_t.serial, opts_init)
  ambient_chem = {}
  if micro.opts_init.chem_switch:
    ambient_chem = dict((v, state[k]) for k,v in _Chem_g_id.items())
  micro.init(state["th_d"], state["r_v"], state["rhod"], ambient_chem=ambient_chem)

  return micro


def _micro_step(micro, state, info, opts):
  '''Microphysics step for lagrangian scheme'''
  libopts = lgrngn.opts_t()
  libopts.cond = True
  libopts.coal = False
  libopts.adve = False
  libopts.sedi = False
  libopts.ice_nucl = opts["ice_nucl"]
  libopts.depo = opts["depo"]

  # chemical options
  if micro.opts_init.chem_switch:
    # chem processes: dissolving, dissociation, reactions
    libopts.chem_dsl = opts["chem_dsl"]
    libopts.chem_dsc = opts["chem_dsc"]
    libopts.chem_rct = opts["chem_rct"]

  # get trace gases
  ambient_chem = {}
  if micro.opts_init.chem_switch:
    ambient_chem = dict((v, state[k]) for k,v in _Chem_g_id.items())

  # call libcloudphxx microphysics
  micro.step_sync(libopts, state["th_d"], state["r_v"], state["rhod"], ambient_chem=ambient_chem)
  micro.step_async(libopts)

  # update state after microphysics (needed for below update for chemistry)
  _stats(state, info)

  # update in state for aqueous chem (TODO do we still want to have aq chem in state?)
  if micro.opts_init.chem_switch:
    micro.diag_all() # selecting all particles
    for id_str, id_int in _Chem_g_id.items():
      # save changes due to chemistry
      micro.diag_chem(id_int)
      state[id_str.replace('_g', '_a')] = np.frombuffer(micro.outbuf())[0]
  if micro.opts_init.ice_switch:
    micro.diag_ice()
    micro.diag_ice_mix_ratio()
    state["ice_mix_ratio"] = np.frombuffer(micro.outbuf())[0]