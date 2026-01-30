import os, sys, copy, glob, subprocess, asdf
import numpy as np, astropy.units as u
from sys import path

#pydrad_path = '../pydrad' #os.getcwd()
#path.append(os.path.join(pydrad_path))
#path.append(os.path.join(pydrad_path,'modules'))

#oldcwd = os.getcwd()
#base_path = os.path.join(oldcwd,os.path.pardir)
#path.append(os.path.join(base_path,'modules'))

from aia_tresp import aia_temperature_response
from config_setup import run_hydrad_simulation


from scipy.signal import savgol_filter
from pydrad.configure import Configure
from pydrad.configure.data import get_defaults
from pydrad.configure.util import get_clean_hydrad
from pydrad.parse import Strand
from util import parse_xml_config, get_events

# Normalize the heating per unit area:
def anorm(bconf,l0_in):
	l0 = l0_in.to(l0_in.unit).value
	l, a = bconf['x'].to(l0_in.unit).value, 1.0/bconf['y'].value
	a0 = np.interp(l0,l,a)
	dl = np.zeros(len(l))
	dl[1:-1] = 0.5*(l[1:-1]-l[0:-2]+l[2:]-l[1:-1])
	dl[0] = l[1]-l[0]; dl[-1] = l[-1]-l[-2]
	return a0/(np.sum(a*dl)/np.sum(dl))

# Process HYDRAD output files into uniform arrays as functions of length and time.
# Lengths are interpolated, times are downselected to nearest output interval.
def distill_output(results_path, dt=12.0, nl=254):
	from pydrad.configure import Configure
	from pydrad.configure.data import get_defaults
	from pydrad.configure.util import get_clean_hydrad, run_shell_command
	from pydrad.parse import Strand	

	s = Strand(results_path,read_ine=False, read_hstate=False)
	stimes = s.time.to(u.s).value
	lmax = np.max(s[0].coordinate.value)
	lengs = lmax*(0.5+np.arange(nl))/nl
		
	ti, tf = np.min(stimes), np.max(stimes)
	nt = np.round((tf-ti)/dt).astype(np.int32)+1
	tout = ti+dt*np.arange(nt)
	interp_indices = np.zeros(nt,dtype=int)
	interp_times = np.zeros(nt)
	vel0 = np.zeros([nt,nl])
	dens0 = np.zeros([nt,nl])
	temp0=np.zeros([nt,nl])
	temp_ion0=np.zeros([nt,nl])
	
	for i in range(0,nt): 
		interp_indices[i] = np.argmin(np.abs(stimes-tout[i]))
		interp_times[i] = stimes[interp_indices[i]]
		ii=interp_indices[i]		
		vel0[i] = np.interp(lengs, s[ii].coordinate.value,s[ii].velocity.to(u.cm/u.s).value)
		dens0[i] = np.interp(lengs, s[ii].coordinate.value,s[ii].hydrogen_density.to(u.cm**(-3)).value)
		temp0[i] = np.interp(lengs, s[ii].coordinate.value, s[ii].electron_temperature.to(u.Kelvin).value)
		temp_ion0[i] = np.interp(lengs, s[ii].coordinate.value, s[ii].hydrogen_temperature.to(u.Kelvin).value)

	return {'lengs':lengs, 'times':interp_times, 'vel':vel0, 'dens':dens0, 'temp':temp0, 'iontemp':temp_ion0}

# Find the heating locations on the loop, interpolating heights back to lengths for HYDRAD:
def find_heatloc(heatheight, looplength, loopheight):
	nl = len(looplength)
	halfnl = nl//2
	loc0 = 0.5*np.max(looplength)
	if(heatheight > np.max(loopheight)):
		locs = [loc0,loc0]
	else:
		locs = []
		for i in range(0,nl):
			if(loopheight[i+1] > heatheight and loopheight[i] < heatheight):
				locs.append(looplength[i] + (looplength[i+1]-looplength[i])*(heatheight-loopheight[i])/(loopheight[i+1]-loopheight[i]))
				break
		for i in range(nl-1,0,-1):
			if(loopheight[i] < heatheight and loopheight[i-1] > heatheight):
				locs.append(looplength[i] + (looplength[i-1]-looplength[i])*(heatheight-loopheight[i])/(loopheight[i-1]-loopheight[i]))
				break

	return locs

# Generate a HYDRAD config dictionary:
def generate_config(run_index, config_directory, config_template, filenames, bh_location,
					loop_areas, hloc, hsiz, ttot, heating, bh_fac, poly_grav=False, hfac=1.0):

	config = copy.deepcopy(config_template)
	loopid_str = os.path.basename(filenames[run_index])[-10:-4]
	iloop = int(loopid_str)
	
	# Read xml file and pull heating events:
	config_data = parse_xml_config(filenames[run_index])
	loop_length = (config_data['loop_length']*u.cm)
	events = get_events(config_data['heating'],loop_length,bh_location,-1e101*u.cm/loop_length)
	
	# Pull info from loop_areas:
	l_s = loop_areas['lbin_cents']*loop_length
	l_z = loop_areas['segment_heights'][iloop]*u.cm
	l_a = loop_areas['segment_relareas'][iloop]*u.cm*u.cm
	l = loop_areas['lbin_cents']
	loopvols = loop_areas['area_norms'][iloop]*loop_areas['loop_amaxes'][iloop]*loop_length*u.cm*u.cm
	
	llocs = find_heatloc(hloc, l_s, l_z) # Find heating location

	# set loop length and heating location
	config['general']['loop_length'] = (np.round(loop_length.to(u.Mm)*10)*0.1).to(u.cm)
	config['initial_conditions']['heating_location'] = 0.5*config['general']['loop_length']

	# Set magnetic field/loop expansion:
	B = 0.1 * 1/(l_a/np.max(l_a))
	config['general']['poly_fit_magnetic_field'] = {'x':l_s, 'y':B*u.Gauss, 'domains':[0,1], 'order':4}

	# set inclination (sub for gravity?)
	inclination = np.arccos(np.clip((l_z.max())/(loop_length/np.pi), 0, 1))
	config['general']['loop_inclination'] = inclination.to(u.deg)
	if(poly_grav):
		dz_ds = np.gradient(l_z,l_s) # dz/ds
		dz_ds_smth = savgol_filter(dz_ds,50,3)
		config['general']['poly_fit_gravity'] = {'x':l_s, 'y':-dz_ds_smth*(u.cm/u.s**2), 'domains':[0,1], 'order':5}
		config['initial_conditions']['use_poly_fit_gravity']  = True
		
	heat0 = copy.deepcopy(events[0])
	heat0['scale_height'] = hsiz # 0.04*config['general']['loop_length'] # 1e300*u.cm # 
	heat0['rise_duration'] = 300 *u.s 
	heat0['total_duration'] = ttot * u.s 

	normlengs = config['general']['loop_length']*np.arange(1000)/999.0
	#hnorm = (2*np.pi*np.clip(heat0['scale_height']/(config['general']['loop_length']),0,1)**2)
	
	if heating:
		heat1 = copy.deepcopy(heat0)
		heat1['location'] = llocs[0]*config['general']['loop_length']/loop_length
		norm1 = np.mean(np.exp(-0.5*(normlengs-heat1['location'])**2/(heat1['scale_height']**2)))
		anorm1 = anorm(config['general']['poly_fit_magnetic_field'], heat1['location'])
		if(len(llocs)==2): # Loop is closed
			heat2 = copy.deepcopy(heat0)
			heat2['location'] = llocs[1]*config['general']['loop_length']/loop_length
			norm2 = np.mean(np.exp(-0.5*(normlengs-heat2['location'])**2/(heat2['scale_height']**2)))
			anorm2 = anorm(config['general']['poly_fit_magnetic_field'], heat2['location'])
			heat1['rate'] = hfac*0.5*heat1['rate']/norm1/(0.5*(anorm1+anorm2))
			heat2['rate'] = hfac*0.5*heat2['rate']/norm2/(0.5*(anorm1+anorm2))
			config['general']['open_field']=False
			config['heating']['events'] = [heat1,heat2]
		else:
			heat1['rate'] = hfac*heat1['rate']/norm1/anorm1
			config['general']['open_field']=True
			config['heating']['events'] = [heat1]
		print(len(llocs),llocs[0],norm1,anorm1, heat1['rate'])
		
		bgrd = {'use_initial_conditions':False, 'location':0.5*config['general']['loop_length'], 'scale_height': 1e300*u.cm, 'rate':bh_fac*heat0['rate']}		
		config['general']['total_time'] = ttot * u.s    
		config['heating']['background'] = bgrd

	return config, l_s, l_z, llocs, loopid_str

def pydrad_runner(config_args):
	oldcwd = os.getcwd()
	config = config_args['config']
	hydrad_dir = config_args['hydrad_dir']
	outpath = config_args['outpath']
	loopid_str = config_args['loopid_str']
	hydrad_config_path = config_args['hydrad_config_path']
	hydrad_config_savefile = os.path.join(hydrad_config_path,f'hydrad_config_{loopid_str}.asdf')
	asdf.AsdfFile(config).write_to(hydrad_config_savefile, all_array_storage='inline')
	# Use absolute path for logfile to avoid issues when changing directories
	log_dir = os.path.join(oldcwd, 'logs')
	os.makedirs(log_dir, exist_ok=True)
	logfile = os.path.join(log_dir, f'loop{loopid_str}.log')
	results_path = run_hydrad_simulation(hydrad_config_savefile, hydrad_dir)
	os.chdir(results_path)
	fin=True
	try: run_results = subprocess.run('./HYDRAD.exe > '+logfile,timeout=86400, shell=True)
	except Exception as e: fin=False
	os.chdir(oldcwd)
	if(fin):
		pydrad_output = distill_output(results_path)
		np.savez_compressed(os.path.join(outpath,'loop_'+loopid_str+'.npz'),**pydrad_output)
	#subprocess.run('rm -r '+results_path,shell=True)
