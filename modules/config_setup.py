import os
from sys import path
import argparse
import glob
import asdf 
import copy
import numpy as np

path.append(os.path.join(os.getcwd(),'modules'))
from pydrad.configure import Configure
from pydrad.configure.util import get_clean_hydrad, run_shell_command
from pydrad.configure.data import get_defaults
from astropy import units as u

from util import parse_xml_config, get_events


def run_hydrad_simulation(hydrad_config_savefile, hydrad_run_dir):

	if(hydrad_run_dir is None): hydrad_run_dir = os.path.join(os.path.dirname(hydrad_config_savefile),os.path.pardir,'hydrad_runs')

	#hydrad_config_path = '/Users/willashfield/nanoflares/files/hydrad_configs/*'
	#hydrad_run_dir = '/Users/willashfield/nanoflares/files/hydrad_runs/'

	hydrad_clean = os.path.join(hydrad_run_dir,'hydrad-clean')
	if not os.path.exists(hydrad_clean):
		get_clean_hydrad(hydrad_clean, from_github=True)


	#config_files = sorted(glob.glob(hydrad_config_path))
	#hydrad_config_savefile = config_files[0]
	#hydrad_config_savefile = f'hydrad_config_{loop_str}.asdf'

	with asdf.open(hydrad_config_savefile) as af:
		config = copy.deepcopy(dict(af.tree))

	loop_str = hydrad_config_savefile.split('_')[-1].split('.')[0]
	print(hydrad_config_savefile,loop_str)

	# configure and run simulation
	print('configure:')
	c = Configure(config)
	hydrad_results = os.path.join(hydrad_run_dir, f'steady-run-{loop_str}_heating')
	print('setup:')
	print(config['general']['poly_fit_magnetic_field']['x'])
	c.setup_simulation(hydrad_results, hydrad_clean, overwrite=True)

	print(f"Original loop length: {config['general']['loop_length']}")
	print(f"Min cells: {c.minimum_cells}")
	print(f"Max cells: {c.maximum_cells}")

	print(c.hydrad_cfg)  

	#run_shell_command(os.path.join(hydrad_results, 'HYDRAD.exe'))

	return hydrad_results


def main():

	parser = argparse.ArgumentParser(description="Run HYDRAD simulation with specified configuration.")
	parser.add_argument('config')
	parser.add_argument('rundir',nargs='?',default=None)
	parser.add_argument('--tmpdir', type=str, default='hydrad_test', help='Temporary directory for HYDRAD simulation')
	#parser.add_argument('--config_filename', type=str, default='config_test.json', help='Configuration filename for the simulation')
	args = parser.parse_args()

	#tmpdir = 'hydrad_test'
	#config_filename = 'config_test.json'

	results_path = run_hydrad_simulation(args.config, args.rundir)
	print(f"Simulation completed successfully. Results saved to: {results_path}")
    #try:
     #   results_path = run_hydrad_simulation(args.config, args.rundir, args.tmpdir)
     #   print(f"Simulation completed successfully. Results saved to: {results_path}")
    #except Exception as e:
     #   print(f"Error running simulation: {e}")


if __name__ == "__main__":
    main()
