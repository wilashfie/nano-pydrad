# run_hydrad.py
import importlib, numba, os, sys, time, copy, glob, asdf, subprocess, multiprocessing
import numpy as np, astropy.units as u
from tqdm.auto import tqdm
from sys import path
from numpy.random import Generator, PCG64
import argparse

pydrad_path = '../pydrad'
path.append(os.path.join(pydrad_path))
from pydrad.configure import Configure
from pydrad.configure.data import get_defaults
from pydrad.configure.util import get_clean_hydrad

oldcwd = os.getcwd()
base_path = os.path.join(oldcwd, os.path.pardir)
path.append(os.path.join(base_path, 'modules'))

from aia_tresp import aia_temperature_response
from batch_runner import generate_config, distill_output, pydrad_runner
from config_setup import run_hydrad_simulation
from util import parse_xml_config, get_events


def main(batchid, nthread=8):
    ttot = 3600 * 24
    surface_gravity = 27400
    bh_fac = 0.025
    heating = True
    bh_location = 0.5

    config0 = get_defaults()
    config0['initial_conditions']['use_poly_fit_magnetic_field'] = True
    config0['general']['output_interval'] = 12 * u.s
    config0['grid']['maximum_refinement_level'] = 12
    config0['general']['footpoint_height'] = 3.0e8 * u.cm

    hpos = 5.5e8 * u.cm
    hsiz = 2.0e8 * u.cm
    hloc = config0['general']['footpoint_height'] + hpos

    ebtel_config_path = '../files/runs/heat_config_runs_h0.6_g0.0/hydro_config/*.xml'
    batchlist_file = os.path.join('../files/save', 'loop_batches_80percent.csv')
    area_savefile = os.path.join('../files/save', 'loop_areas_3.0.npz')

    hydrad_config_path = '../files/hydrad_configs/'
    hydrad_dir = '../files/hydrad_runs'
    hydrad_clean = os.path.join(hydrad_dir, 'hydrad-clean')
    outpath = os.path.join(hydrad_dir, 'pydrad_output')

    os.makedirs(outpath, exist_ok=True)
    os.makedirs(hydrad_config_path, exist_ok=True)
    os.makedirs('../logs', exist_ok=True)

    ebtel_xml_files = sorted(glob.glob(ebtel_config_path))
    loop_areas = dict(np.load(area_savefile, allow_pickle=False))
    batches = np.loadtxt(batchlist_file).astype(np.int32)
    batch = batches[batches[:, 0] == batchid]

    print(f"Batch {batchid}: {len(batch)} loops, {nthread} workers")

    config_args = []
    for run_index in tqdm(batch[:, 1]):
        config, l_s, l_z, llocs, loopid_str = generate_config(
            run_index, hydrad_config_path, config0, ebtel_xml_files,
            bh_location, loop_areas, hloc, hsiz, ttot, heating, bh_fac, hfac=10.0
        )
        config_args.append({
            'config': config,
            'hydrad_dir': hydrad_dir,
            'outpath': outpath,
            'loopid_str': loopid_str,
            'hydrad_config_path': hydrad_config_path,
        })

    pool = multiprocessing.Pool(nthread)
    r = pool.map_async(pydrad_runner, config_args)
    r.wait()
    pool.close()
    pool.join()
    print(f"Batch {batchid} complete.")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Run HYDRAD batch simulations')
    parser.add_argument('batchid', type=int, help='Batch number to run')
    parser.add_argument('--nthread', type=int, default=8, help='Number of parallel workers (default: 8)')
    args = parser.parse_args()
    main(args.batchid, args.nthread)