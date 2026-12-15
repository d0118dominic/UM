
#%%
import pyspedas
import numpy as np
import matplotlib.pyplot as plt
import sys
import math 
from pyspedas.projects.kyoto import dst

from pyspedas import get_data
from pyspedas import store_data
from pyspedas import timespan
from pyspedas import tplot_options

from pyspedas import tplot
from pyspedas import tinterpol

# List of useful physical constants
me = 9.1094e-31 #kg                                
mi = 1837*me
mu0 = 1.2566370e-06  #;m kg / C^2
eps0 = 8.85e-12   # C^2/Nm^2
e = 1.602e-19 #C
Z = 1 # 1 for H+, 2 for He2+
gamma = 5/3
kb = 1.380649e-23
Vsw = 400
#electron mass (kg)
#mi = 1837 * me       # ion mass ≈ proton mass (kg)
#mu0 = 1.2566370e-06  # permeability of free space / magnetic constant (H/m)
#eps0 = 8.85e-12      # permittivity of free space / electric constant (F/m)
#e = 1.602e-19        # elementary charge (C)
#Z = 1                # ion charge number (1 for H+, 2 for He2+, etc.)
#gamma = 5/3          # adiabatic index (monatomic ideal gas)
#kb = 1.380649e-23    # Boltzmann constant (J/K)



# List of useful physical constants
me = 9.1094e-31 #kg                                
mi = 1837*me
mu0 = 1.2566370e-06  #;m kg / C^2
eps0 = 8.85e-12   # C^2/Nm^2
e = 1.602e-19 #C
Z = 1 # 1 for H+, 2 for He2+
gamma = 5/3
kb = 1.380649e-23
Vsw = 400
#electron mass (kg)
#mi = 1837 * me       # ion mass ≈ proton mass (kg)
#mu0 = 1.2566370e-06  # permeability of free space / magnetic constant (H/m)
#eps0 = 8.85e-12      # permittivity of free space / electric constant (F/m)
#e = 1.602e-19        # elementary charge (C)
#Z = 1                # ion charge number (1 for H+, 2 for He2+, etc.)
#gamma = 5/3          # adiabatic index (monatomic ideal gas)
#kb = 1.380649e-23    # Boltzmann constant (J/K)

#%%
# takes a tplot variable and turns it into a simpler numpy array


#FUNCTION BLOCK === 
def reform(var):
	if not isinstance(var[1][0],np.ndarray):
		newvar = np.zeros(len(var[0]))
	elif isinstance(var[1][0][0],np.ndarray):
		newvar = np.zeros([len(var[0]),len(var[1][0]),len(var[1][0][0])])
	elif isinstance(var[1][0],np.ndarray):		
		newvar = np.zeros([len(var[0]),len(var[1][0])])
	for i in range(len(var[0])-1):
		newvar[i] = var[1][i]
	return newvar

# takes the timerange (trange) in [start,stop] format, and returns the number of minutes
def duration(trange):
	from datetime import datetime as dt
	start = dt.strptime(trange[0], '%Y-%m-%d/%H:%M')
	stop = dt.strptime(trange[1], '%Y-%m-%d/%H:%M')
	duration = stop-start
	duration_s = duration.total_seconds()
	duration_m = duration_s/60 #minutes
	duration_h = duration_m/60 #hours
	return duration_m


# takes an array of some length and a timerange in [start,stop] format and determines how many elements of the array corresponds to 1 minute 
# (so an array of length 120 representing an hour of data would return a value of 2, because 2 data points of that array represent a minute)
def minute_int(timeax,trange):
	steps = len(timeax)
	minutes = duration(trange)
	minute = np.ceil(steps/minutes)
	return int(minute)

# takes a timeseries and compute the mean (basically smooth out small fluctuations over some interval)
def get_mean(var,int):   
	box = np.ones(int)/int
	smoothed_var = np.convolve(var,box,mode='same')
	return smoothed_var

# computes mean of each vector component (the n_minutes & minuteinterval stuff will be explained later)
def get_vecmean(vec,interval):   # Vector mean
	vec1_mean = get_mean(vec[:,0],interval)
	vec2_mean = get_mean(vec[:,1],interval)
	vec3_mean = get_mean(vec[:,2],interval)
	vec_mean = np.zeros_like(vec)
	for i in range(len(vec_mean)): vec_mean[i] = np.array([vec1_mean[i],vec2_mean[i],vec3_mean[i]])
	return vec_mean

# calculates the difference between 2 vectors, returns the difference vector and the normalized difference vector 
# (typically I was calculating the difference between a variable and its mean, thus the name)
def get_delta(vec,vec_mean):
	dvec = vec - vec_mean
	dvec_norm = dvec/np.linalg.norm(vec_mean)
	return dvec,dvec_norm

# calculates the difference between 2 scalars, returns the difference and normalized difference
def get_deltascalar(var,var_mean):
	dvar = var - var_mean
	dvar_norm = dvar/var_mean
	return dvar,dvar_norm

# given a magnetic field, density, and mass (usually use mi), this calculates the Alfven velocity
def get_va(B,n,m):
	va = np.linalg.norm(B)/np.sqrt(mu0*n*m)
	return va


def filter_deflections(var,threshold):
	# newvar = np.array([])
	newvar = []
	for i in range(len(var)):
		if (abs(var[i])>=threshold):
			newvar.append(var[i]) 
		else: 
			pass
	return np.array(newvar)

def get_bin_edge_labels(bins, bin_width):
	labels = []
	for left_edge in bins:
		right_edge = left_edge + bin_width
		labels.append(f'{left_edge}-{right_edge}')
	return labels

def get_nideltas (t_windows,ni):
	#vx = V[:, 0]
	delta_nivar_array = []
	# protect against going out of bounds from the array 
	for i in range(len(t_windows) - 1):

		# These are the time windows <B>_ts - <B>_tL / <B>_tL 
		T_small = t_windows[i]
		T_large = t_windows[i+1]
		# Compute moving-average magnetic field values using
		# the small and large time windows
		var_small = get_mean(ni, T_small)
		var_large = get_mean(ni, T_large)

		delta_var = (var_small - var_large) / var_large
		delta_nivar_array.append(delta_var)

	return np.abs(np.array(delta_nivar_array))


# helper fun for creating a array of ['0-200' .................] ~ building strings for the 
# x axis 
def get_span_labels(edges):
	labels = []
	for i in range(len(edges)-1):
		labels.append(f'{int(edges[i])}-{int(edges[i+1])}')
	return labels
#def Convert_sw_RE():
# Combine counts from smaller source bins into larger target intervals.
# For each large interval, find which source-bin centers fall inside it,
# then add those counts together and store the total.
#source_centers ~ [50,150,250,350,450,550,650,750,850,950]
#counts ~ of sw structures within the bins 
#target ~ [0, 200, 400, 600, 800, 1000]
def sw_km_to_Re(Vsw):
	#time 
	earth_rad_km = 6371
	Re_min = (Vsw * 60)/ earth_rad_km
	#distances 
	return Re_min
def Vsw_Tw (t_windows):
	#vx = V[:, 0]
	delta_B_array = []
	# protect against going out of bounds from the array 
	for i in range(len(t_windows) - 1):

		B_small = t_windows[i]
		B_large = t_windows[i+1]

		delta_B = (B_small - B_large) / B_large
		delta_B_array.append((B_small, B_large))

	return delta_B_array
#%%
def sw_km_to_Re(Vsw):	#time 
	earth_rad_km = 6371
	Re_min = (Vsw * 60)/ earth_rad_km
	#distances 

	return Re_min

def get_scaldeltas (t_windows,scalvar):
	#vx = V[:, 0]
	delta_var_array = []
	# protect against going out of bounds from the array 
	for i in range(len(t_windows) - 1):

		# These are the time windows <B>_ts - <B>_tL / <B>_tL 
		T_small = t_windows[i]
		T_large = t_windows[i+1]
		# Compute moving-average magnetic field values using
		# the small and large time windows
		var_small = get_mean(scalvar, T_small*minuteint)
		var_large = get_mean(scalvar, T_large*minuteint)

		delta_var = (var_small - var_large) / var_large
		delta_var_array.append(delta_var)

	return np.abs(np.array(delta_var_array))


def get_vecdeltas (t_windows, vecvar):
	#vx = V[:, 0]
	delta_var_array = []
	# protect against going out of bounds from the array
	 
	for i in range(len(t_windows) - 1):
		# These are the time windows <B>_ts - <B>_tL / <B>_tL 
		T_small = t_windows[i]
		T_large = t_windows[i+1]
		# Compute moving-average magnetic field values using
		# the small and large time windows
		var_small = get_vecmean(vecvar, T_small*minuteint)
		var_large = get_vecmean(vecvar, T_large*minuteint)

		delta_var = (var_small - var_large) / var_large
		delta_var_array.append(delta_var)

	return np.abs(delta_var_array)	
# Gets the angle between two vectors
def get_angle(vec,meanvec):
	term1 = np.dot(vec,meanvec)
	term2 = np.dot(np.linalg.norm(vec),np.linalg.norm(meanvec))
	term3 = term1/term2
	term4 = np.arccos(term3)*180/np.pi
	return term4

# This gets all the angles across t_windows
def get_angles_t(t_windows, vecvar):
    angle_array = []

    for i in range(len(t_windows)-1):

        angle = np.zeros(len(vecvar))

        T_small = t_windows[i]
        T_large = t_windows[i+1]

        vec_small = get_vecmean(vecvar, int(T_small * minuteint))
        vec_large = get_vecmean(vecvar, int(T_large * minuteint))

        for j in range(len(vec_small)):
            angle[j] = get_angle(vec_small[j], vec_large[j])

        angle_array.append(angle)

    return angle_array


def get_counts(data_arr,threshold):
	counts_list = []
	#threshold = 0.05
	for i in range(len(t_windows) - 1):
		mask = data_arr[i]>=threshold
		number1 = len(data_arr[i][mask])
		counts_list.append(number1)
	return counts_list

def get_counts_mask(data_arr,data_arr2,threshold):
	counts_list = []
	
	for i in range(len(t_windows) - 1):
		mask = (data_arr[i]>=threshold) & (data_arr2[i]>=threshold)
		number1 = len(data_arr[i][mask])
		counts_list.append(number1)
	return counts_list

# to use this cal the midpoint of the arr get the req counts within the data and choose which 
# edges you want to use 
def aggregate_counts_by_bounds(source_centers, source_counts, target_edges):
	aggregated = []
	for i in range(len(target_edges)-1):
		left = target_edges[i]
		right = target_edges[i+1]

		# Find source-bin centers inside the current interval

		mask = (source_centers >= left) & (source_centers < right)

		# Add the counts from those selected bins
		aggregated.append(int(np.sum(np.array(source_counts)[mask])))
	return np.array(aggregated)



def get_angles_t(t_windows, vecvar):
    angle_array = []
    for i in range(len(t_windows) - 1):
        angle = np.zeros(len(timeax))
        T_small = t_windows[i]
        T_large = t_windows[i+1]
        vec_small = get_vecmean(vecvar, int(T_small * minuteint))
        vec_large = get_vecmean(vecvar, int(T_large * minuteint))
        for j in range(len(vec_small)):
            angle[j] = get_angle(vec_small[j], vec_large[j])
        angle_array.append(angle)
    return angle_array


def y_error_bars(var,counts,p):
	y_error = []

	for var in counts:
		
		result = var * p

		error = y_error.append(result)
	
	return error 


def make_d_windows(start = 0,stop=100,increment= 1000):
	n = 11
	a = np.zeros(n)
	for i in range(len(a)):
		
		a[i] = 100*i
	a[0] = 4
	return a

def make_labels(d_windows):
    return [f"{d_windows[i]}-{d_windows[i+1]}" for i in range(len(d_windows) - 1)]




def get_counts_multi(data_arr,Bthreshold=0,Vthreshold=0,Nthreshold=0):
	counts_list = []
	#threshold = 0.05
	for i in range(len(t_windows) - 1):
		# Set masks for B,V,and N variables
		mask_B = (dBmag_mean[i]>=Bthreshold)
		mask_V = (dvmag_mean[i]>=Vthreshold)
		mask_N = (dni_mean[i]>=Nthreshold)
		count = len(data_arr[i][mask_B & mask_V & mask_N])
		counts_list.append(count)
	return counts_list
#HIGH AND LOW 


# This is what the highcounts version would look like 
def get_highcounts_multi(data_arr,Bthreshold=0,Vthreshold=0,Nthreshold=0):
	counts_list_high = []
	#threshold = 0.05
	for i in range(len(t_windows) - 1):
		# Set masks for B,V,and N variables
		mask_B_high = (dBmag_high[i]>=Bthreshold)
		mask_V_high = (dvmag_high[i]>=Vthreshold)
		mask_N_high = (dni_high[i]>=Nthreshold)
		count = len(data_arr[i][mask_B_high & mask_V_high & mask_N_high])
		counts_list_high.append(count)
	return counts_list_high


def get_lowcounts_multi(data_arr,Bthreshold=0,Vthreshold=0,Nthreshold=0):
	counts_list_low = []
	#threshold = 0.05
	for i in range(len(t_windows) - 1):
		# Set masks for B,V,and N variables
		mask_B_low = (dBmag_low[i]>=Bthreshold)
		mask_V_low = (dvmag_low[i]>=Vthreshold)
		mask_N_low = (dni_low[i]>=Nthreshold)
		count = len(data_arr[i][mask_B_low & mask_V_low & mask_N_low])
		counts_list_low.append(count)
	return counts_list_low


# END OF FUNCTION BLOCK === 


#%%
#GETING THE DATA FOR THE SOLAR WIND IN A TIME STEP 
trange=['2019-01-01/00:00', '2019-01-20/00:00']
# trange=['2019-01-20/00:00', '2019-01-30/00:00']
swe_vars = pyspedas.projects.wind.swe(trange=trange,no_update=True)
# denstiy 
mfi_vars = pyspedas.projects.wind.mfi(trange=trange,no_update=True)

# 2. Load SYM-H (High-resolution Dst index from Kyoto)
# This loads 1-minute resolution sym_h data into pytplot
# pyspedas.kyoto.dst(trange=trange, datatype='symh')
# dst(trange=trange, datatype='symh')
# Define variable names for convenience
B_name='BGSE'
ni_name='N_elec'
vi_name = 'U_eGSE'
pos_name = 'DIST'

#Extract SYM-H values
# symh_data = p.get_data('sym_h')
# symh_time = symh_data.times
# symh_values = symh_data.y

# Interopolate variables to same cadence
interpvar_name = vi_name # Choose which variable to interpolate everything to 
interpdata = get_data(interpvar_name) # Get the interp var data
timeax = interpdata.times # Get the time axis of the interp var
minuteint = minute_int(timeax,trange) # Get the number of data points equal to one minute
tinterpol(B_name,interpvar_name,newname='B')
tinterpol(ni_name,interpvar_name,newname='ni') 
tinterpol(vi_name,interpvar_name,newname='vi') 


Bvecs = 1e-9*reform(get_data('B')) # Converting from nanotesla to Tesla
vivecs = 1e3*reform(get_data('vi')) #converting km/s to m/s
ni = 1e6*reform(get_data('ni')) # Converting from cm^-3 to m^-3

#%%
# Get B and v magnitudes and Alfven speed
Bmag = np.zeros(len(timeax)) # this just creates the array of the correct length
vmag = np.zeros(len(timeax)) 
va = np.zeros(len(timeax))

for i in range(len(timeax)):
	Bmag[i] = np.linalg.norm(Bvecs[i]) 
	vmag[i] = np.linalg.norm(vivecs[i]) 
	va[i] = get_va(Bvecs[i],ni[i],mi)   

# Store as tplot variables
store_data('Bvecs', data = {'x':timeax,'y':1e9*Bvecs}) # with a factor to convert Tesla to nanotesla 
store_data('Bmag', data = {'x':timeax,'y':1e9*Bmag}) # with a factor to convert Tesla to nanotesla 
store_data('vmag', data = {'x':timeax,'y':1e-3*vmag}) 
store_data('va', data = {'x':timeax,'y':1e-3*va}) # with a factor to convert m/s to km/s


#%%

#%%
#THIS CELL CALCUATES THE WIND SPEED
windspeed = np.nanmean(1e-3*vmag) # Get mean wind speed mag in km/s
v = sw_km_to_Re(windspeed) # Convert wind speed from km/s to Re/min

# d_windows=np.array([4,10,100,1000]) # Re
d_windows = np.array([4,10,100,1000,10000])
t_windows = []
for i in d_windows: t_windows.append(int(np.round(i/v)))
t_windows = np.array(t_windows)

t_windows_test = t_windows
#%%<Vs> - <VL> / <VL> deltas for vars stored in a var
dBmag = get_scaldeltas(t_windows_test, Bmag)
dni = get_scaldeltas(t_windows_test, ni)
dvmag = get_scaldeltas(t_windows_test, vmag)
dBvecs = get_vecdeltas(t_windows_test, Bvecs)
dvvecs = get_vecdeltas(t_windows_test, vivecs)
dB_angles = get_angles_t(t_windows_test, Bvecs)
dv_angles = get_angles_t(t_windows_test, vivecs) 

#%%
#Windspeeds in km/s =========
windspeed = 1e-3*np.nanmean(vmag)
windspeed_High = 1e-3*np.percentile(vmag,90)
windspeed_Low = 1e-3*np.percentile(vmag,10)

#Windspeeds in Re/min =============
sw_high = sw_km_to_Re(windspeed_High)#RE per min
sw_low = sw_km_to_Re(windspeed_Low)
sw_mean = sw_km_to_Re(windspeed)

print(r"Average Windspeed: ", windspeed, r'km/s')
print(r"Low: ", windspeed_Low, r'km/s')
print(r"High: ", windspeed_High, r'km/s')
#%%
# Set v to either sw_mean, sw_low, or sw_high
v_low = sw_low
v_high = sw_high
v_mean = sw_mean

# Define d_windows in Re/min
d_windows = np.array([4,10,100,1000,10000])
#d_windows = np.array([4,10,100,200,300,400,500,600,700,800,900,1000])

#LARGER DISTANCE WINDOWS 1000+ 

#d_windows = np.array([4,100,200,300,400,500,600,700,800,900,1000,1100,1200,1300,1400,1500,1600,1700,1800,1900,2000])
# d_windows = np.array([4,100,200,300,400,500,600,700,800,900,1000,1500])#,1100,1200,1300,1400,1500,1600,1700,1800,1900,2000])
# d_windows = np.array([1000,2000,3000,4000,5000,6000,7000,8000,9000,10000])#,1100,1200,1300,1400,1500,1600,1700,1800,1900,2000])


x = np.arange(len(d_windows)-1)
#d_windows = make_d_windows()
#T WINDOWS FOR SLOW HIGH MEAN SOLAR WIND USING THE CAL SOLAR WIND LOW HIGH MEAN 
# Get t_windows (list of integers)
t_windows_low = []
for i in d_windows: t_windows_low.append(int(np.round(i/v_low)))
t_windows = np.array(t_windows_low)


t_windows_high = []
for i in d_windows: t_windows_high.append(int(np.round(i/v_high)))
t_windows = np.array(t_windows_high)


t_windows_mean = []
for i in d_windows: t_windows_mean.append(int(np.round(i/v_mean)))
t_windows = np.array(t_windows_mean)
print("High: ",v_high)
print("Low: ", v_low)
print("Mean: ", sw_mean)


print("Mean: " ,len(t_windows_mean))
print("High:" ,len(t_windows_high))
print("Low: " ,len(t_windows_low))
#%%

#THIS CELL CALCUATES THE <VAR_s> - < VAR_L > / <VAR_L> FOR EACH VAR	USEING FUNCITON ABOVE 

# Get the Delta arrays with the t_windows vals
dBmag_mean = get_scaldeltas(t_windows_mean,Bmag)
dni_mean = get_scaldeltas(t_windows_mean, ni)
dvmag_mean = get_scaldeltas(t_windows_mean , vmag)
dBvecs_mean = get_vecdeltas(t_windows_mean, Bvecs)
dvvecs_mean = get_vecdeltas(t_windows_mean, vivecs)
dB_angles_mean = get_angles_t(t_windows_mean, Bvecs)
dv_angles_mean = get_angles_t(t_windows_mean, vivecs) 


dBmag_high = get_scaldeltas(t_windows_high,Bmag)
dni_high = get_scaldeltas(t_windows_high, ni)
dvmag_high = get_scaldeltas(t_windows_high , vmag)
dBvecs_high = get_vecdeltas(t_windows_high, Bvecs)
dvvecs_high = get_vecdeltas(t_windows_high, vivecs)
dB_angles_high = get_angles_t(t_windows_high, Bvecs)
dv_angles_high = get_angles_t(t_windows_high, vivecs) 


dBmag_low = get_scaldeltas(t_windows_low,Bmag)
dni_low = get_scaldeltas(t_windows_low, ni)
dvmag_low = get_scaldeltas(t_windows_low , vmag)
dBvecs_low = get_vecdeltas(t_windows_low, Bvecs)
dvvecs_low = get_vecdeltas(t_windows_low, vivecs)
dB_angles_low = get_angles_t(t_windows_low, Bvecs)
dv_angles_low = get_angles_t(t_windows_low, vivecs) 
#%%
# THIS CELL RUNS A TRIPLE CONDITION
#  Customize multiple different conditions
BTH,VTH,NTH = 0.05,0.05,0.05
counts_multi = get_counts_multi(dBmag_mean,BTH, VTH, NTH)
counts_multi_low = get_lowcounts_multi(dBmag_mean,BTH, VTH, NTH)
counts_multi_high = get_highcounts_multi(dBmag_mean,BTH, VTH, NTH)

high =  np.array(counts_multi_high)
low =   np.array(counts_multi_low)
mean =   np.array(counts_multi)

Transpose_arr = np.array([high,low]).T
Top_of_bar = max(Transpose_arr[1])
Bottom_of_bar = min(Transpose_arr[0])


lower_error = np.abs(mean - low)
lower_error_d = lower_error - Bottom_of_bar

upper_error = np.abs(high - mean)
upper_error_d = upper_error - Bottom_of_bar

asy_error = np.abs([lower_error_d,upper_error_d])

avg_low_err = np.mean(lower_error_d)
avg_up_err = np.mean(upper_error_d)


error_label = f"Error Bars Mean: (Low: -{avg_low_err:.1f}, Up: +{avg_up_err:.1f})"
#%%

#THIS CELL PRINTS ARRAYS AND GETS COUNTS FOR B V D 
##B ~ VECTOR V ~ VECTOR  | HIGH , LOW , MEAN |
threshold = 0.05
TH = 0.05
#LOW
counts_db_low      = get_counts(dBmag_low, threshold)
counts_dv_low      = get_counts(dvmag_low, threshold)
counts_dni_low    = get_counts(dni_low, threshold)
counts_dBvecs_low  = get_counts(dBvecs_low, threshold)
counts_dvvecs_low  = get_counts(dvvecs_low, threshold)
print("counts_db_low: " , counts_db_low)
print("counts_dv_low: " , counts_dv_low)
print("counts_dni_low: " , counts_dni_low)
print("counts_dbvec_low: " , counts_dBvecs_low)
print("counts_dvvec_low: " , counts_dvvecs_low)

#HIGH

counts_db_high      = get_counts(dBmag_high, threshold)
counts_dv_high      = get_counts(dvmag_high, threshold)
counts_dni_high     = get_counts(dni_high, threshold)
counts_dBvecs_high  = get_counts(dBvecs_high, threshold)
counts_dvvecs_high  = get_counts(dvvecs_high, threshold)

print("counts_db_high: " , counts_db_high,'\n','\n','\n')
print("counts_dv_high: " , counts_dv_high)
print("counts_dni_high: " , counts_dni_high)
print("counts_dbvec_high:" , counts_dBvecs_high)
print("counts_dvvec_high: " , counts_dvvecs_high,'\n','\n','\n')
#MEAN

counts_db      = get_counts(dBmag_mean, threshold)
counts_dv      = get_counts(dvmag_mean, threshold)
counts_dni     = get_counts(dni_mean, threshold)
counts_dBvecs  = get_counts(dBvecs_mean, threshold)
counts_dvvecs  = get_counts(dvvecs_mean, threshold)
print("counts_db_mean: " , counts_db)
print("counts_dv_mean: " , counts_dv)
print("counts_dni_mean :" , counts_dni)
print("counts_dbvec_mean: " , counts_dBvecs)
print("counts_dvvec_mean :" , counts_dvvecs,'\n','\n','\n')

#%%

target_edges = d_windows 
x_midpoints = (d_windows[:-1] + d_windows[1:]) / 2

labels = labels = make_labels(d_windows) if 'd_windows' in locals() else [f"W{i+1}" for i in range(10)]

x = np.arange(10)
#VMAG =======================================

high_vmag =  np.array(counts_dv_high)
low_vmag =   np.array(counts_dv_low)
mean_vmag =   np.array(counts_dv)

lower_error_vmag = np.abs(mean_vmag - low_vmag)
upper_error_vmag = np.abs(high_vmag - mean_vmag)
asy_error_vmag =  [lower_error_vmag,upper_error_vmag]

Transpose_arr_vmag = np.array([high_vmag,low_vmag]).T
Top_of_bar_vmag = max(Transpose_arr_vmag[1])
Bottom_of_bar_vmag = min(Transpose_arr_vmag[0])

asy_error_vmag =  [lower_error_vmag,upper_error_vmag]

avg_vmag_low = np.mean(upper_error_vmag)
avg_vmag_upper = np.mean(lower_error_vmag)
error_label_vmag = f"Vmag Error Mean: (Low :-{avg_vmag_low:.1f}, Up: +{avg_vmag_upper:.1f})"

#DNI =========================================
high_dni =  np.array(counts_dni_high)
low_dni =  np.array(counts_dni_low)
mean_dni =    np.array(counts_dni)

lower_error_dni = np.abs(mean_dni - low_dni)
upper_error_dni =  np.abs(high_dni - mean_dni)
asy_error_dni =  [lower_error_dni,upper_error_dni]


Transpose_arr_dni = np.array([high_dni,low_dni]).T
Top_of_bar_dni = max(Transpose_arr_dni[1])
Bottom_of_bar_vmag_dni = min(Transpose_arr_dni[0])

asy_error_dni =  [lower_error_dni,upper_error_dni]

avg_dni_low = np.mean(upper_error_dni)
avg_dni_upper = np.mean(lower_error_dni)
error_label_dni = f"Density Error Mean:  (Low -{avg_dni_low:.1f}, Up: +{avg_dni_upper:.1f})"


#DB ===============================================
high_db =  np.array(counts_db_high)
low_db =  np.array(counts_db_low)
mean_db =  np.array(counts_db)


lower_error_db = np.abs(mean_db - low_db)
upper_error_db =  np.abs(high_db - mean_db)
asy_error_db = [lower_error_db,upper_error_db]


Transpose_arr_db = np.array([high_db,low_db]).T
Top_of_bar_db = max(Transpose_arr_db[1])
Bottom_of_bar_db = min(Transpose_arr_dni[0])

asy_error_db =  [lower_error_db,upper_error_db]

avg_db_low = np.mean(upper_error_db)
avg_db_upper = np.mean(lower_error_db)
#opt
error_label_db = f"Density Error Mean:  (Low -{avg_db_low:.1f}, Up: +{avg_db_upper:.1f})"


x = np.arange(len(mean_db))


width = 0.30
plt.figure(figsize=(14, 10))
#%%


target_edges = d_windows 
x_midpoints = (d_windows[:-1] + d_windows[1:]) / 2

labels = labels = make_labels(d_windows) if 'd_windows' in locals() else [f"W{i+1}" for i in range(10)]


#VMAG =============================================


high_vmag =  np.array(counts_dv_high)
low_vmag =   np.array(counts_dv_low)
mean_vmag =   np.array(counts_dv)

lower_error_vmag = np.abs(mean_vmag - low_vmag)
upper_error_vmag = np.abs(high_vmag - mean_vmag)
asy_error_vmag =  [lower_error_vmag,upper_error_vmag]

#DNI ==============================================
high_dni =  np.array(counts_dni_high)
low_dni =  np.array(counts_dni_low)
mean_dni =    np.array(counts_dni)

lower_error_dni = np.abs(mean_dni - low_dni)
upper_error_dni =  np.abs(high_dni - mean_dni)
asy_error_dni =  [lower_error_dni,upper_error_dni]


#%%
# DB =======================================================
high_db =  np.array(counts_db_high)
low_db =  np.array(counts_db_low)
mean_db =  np.array(counts_db)

lower_error = np.abs(mean_db - low_db)
upper_error =  np.abs(high_db - mean_db)
asy_error_db = [lower_error,upper_error]


#%%

#THIS PLOTS OUT THE B D V NOT A AS A AND COND 
# Single-Threshold Comparison

width = 0.30
#(30,14) linear
plt.figure(figsize=(30, 20))

# DB 
plt.bar(x - width, mean_db, width=width, color="royalblue", label="Solar Wind: Magnetic Field",alpha=0.7)
plt.errorbar(x - width, mean_db, yerr=asy_error_db, fmt='none', ecolor='k',
			  elinewidth=2, capsize=10,capthick=2,label="Error Bars")
# DNI 
plt.bar(x, mean_dni, width=width, color="crimson", label="Solar Wind: Desnity",alpha=0.7)
plt.errorbar(x, mean_dni, yerr=asy_error_dni, fmt='none', 
			 ecolor='k', elinewidth=2, capsize=10,capthick=2)
# VMAG 
plt.bar(x + width, mean_vmag, width=width, color="pink", label="Solar Wind: Velocity",alpha=0.7)
plt.errorbar(x + width, mean_vmag, yerr=asy_error_vmag, fmt='none',
			  ecolor='k', elinewidth=2, capsize=10, capthick=2)
plt.xticks(x, labels,fontsize=45)
plt.xlabel(fr"Scale Size ($R_E$) Threshold: {TH * 100}", fontsize=45)
plt.ylabel("Counts",fontsize=50)
plt.title(fr"Single-Threshold Comparison ~ $\delta B/B$ $\geq$ {TH * 100} | $\delta v/v$ $\geq${TH * 100} | $\delta n/n$ $\geq$ {TH * 100}",fontsize=45)
plt.legend(fontsize=35)
plt.tight_layout()
plt.yscale('log')
plt.yticks(fontsize=45)
plt.xticks(fontsize=35)
plt.ylim(1,1e6)
plt.show()

#%%
#Muilt COND PLOT 
labels = np.array(make_labels(d_windows)) if 'd_windows' in locals() else [f"W{i+1}" for i in range(len(d_windows))]
width = 0.35
plt.figure(figsize=(20,10))
plt.bar(x,counts_multi , label=fr"$\delta B \wedge \delta N \wedge \delta V$")
plt.errorbar(x ,counts_multi , yerr=asy_error, fmt='none', ecolor='black',
			  elinewidth=2, capsize=8, capthick=2 ,label="Error Bar" )
plt.xticks(x, labels,fontsize=20)
plt.yticks(fontsize=25)
plt.xlabel(fr"Scale Size ($R_E$)", fontsize=25)
plt.yscale('log')
plt.legend(fontsize=26)
plt.title(fr'Combined ~ $\delta B \geq {BTH*100}\% \wedge \delta V \geq {VTH*100}\% \wedge \delta N \geq {NTH*100}\%$', fontsize=25)
plt.ylabel('Counts',fontsize=25)


#%%
#Update 8/3/26 Gets Correct Error Bars
#THIS IS A AND COND 
BTH,VTH,NTH = 0.01,0.01,0.01
# Show if its B or dni dni
meancounts = np.array(get_counts_multi(dBmag_mean,BTH, VTH, NTH))
slowcounts = np.array(get_lowcounts_multi(dBmag_low,BTH, VTH, NTH))
fastcounts = np.array(get_highcounts_multi(dBmag_high,BTH, VTH, NTH))


Transpose_arr = np.array([fastcounts,slowcounts]).T
maxcounts = np.array([np.nanmax(Transpose_arr[i]) for i in range(len(meancounts))])
mincounts = np.array([np.nanmin(Transpose_arr[i]) for i in range(len(meancounts))])
span = maxcounts-mincounts # range 
err = span/2 #1/2 = 0 .5
center = maxcounts-err

x_len = np.arange(len(meancounts))

plt.bar(x_len,meancounts)
plt.errorbar(x_len,center,yerr=err,color='k',fmt='none')
plt.yscale('log')
plt.xticks(x_len,labels)
plt.title(fr"Combined ~ $\delta B/B$ $\geq$ {BTH} | $\delta v/v$ $\geq${VTH} | $\delta n/n$ $\geq$ {NTH}")
plt.xlabel("Scale size ($R_E$)")
plt.ylabel("Counts")

#%%

BTH = 0.05
VTH = 0.0
NTH = 0.0

BTH_bmag = BTH

meancounts_B = np.array(get_counts_multi(dBmag_mean,BTH, VTH, NTH))
slowcounts_B = np.array(get_lowcounts_multi(dBmag_low,BTH, VTH, NTH))
fastcounts_B = np.array(get_highcounts_multi(dBmag_high,BTH, VTH, NTH))


Transpose_arr_B = np.array([fastcounts_B,slowcounts_B]).T
maxcounts_B = np.array([np.nanmax(Transpose_arr_B[i]) for i in range(len(meancounts_B))])
mincounts_B = np.array([np.nanmin(Transpose_arr_B[i]) for i in range(len(meancounts_B))])
span_B = maxcounts_B-mincounts_B
err_B = span_B/2
center_B = maxcounts_B-err_B
#TEST
plt.bar(x_len,meancounts_B)
plt.errorbar( x_len, center_B,yerr=err_B ,color="k" , fmt='none')
plt.yscale('log')
plt.title(fr"B > {BTH}")
plt.xticks(x_len,labels)

#%%
# BTH,VTH,NTH = 0.00,0.05,0.00
BTH = 0.0
VTH = 0.03
NTH = 0.0

VTH_vmag = VTH

meancounts_vmag = np.array(get_counts_multi(dvmag_mean,BTH, VTH, NTH))
slowcounts_vmag = np.array(get_lowcounts_multi(dvmag_low,BTH, VTH, NTH))
fastcounts_vmag = np.array(get_highcounts_multi(dvmag_high,BTH, VTH, NTH))


Transpose_arr_vmag = np.array([fastcounts_vmag,slowcounts_vmag]).T
maxcounts_vmag = np.array([np.nanmax(Transpose_arr_vmag[i]) for i in range(len(meancounts_vmag))])
mincounts_vmag = np.array([np.nanmin(Transpose_arr_vmag[i]) for i in range(len(meancounts_vmag))])
span_vmag = maxcounts_vmag-mincounts_vmag
err_vmag = span_vmag/2
center_vmag = maxcounts_vmag-err_vmag
#TEST
plt.bar(x_len,meancounts_vmag)
plt.yscale('log')
plt.xticks(x_len,labels)
plt.errorbar( x_len, center_vmag,yerr=err_B ,color="k" , fmt='none')
plt.ylim(1e4,1e6)



#%%
BTH = 0.0
VTH = 0.0
NTH = 0.04

NTH_dni = NTH

meancounts_dni = np.array(get_counts_multi(dni_mean,BTH, VTH, NTH))
slowcounts_dni = np.array(get_lowcounts_multi(dni_low,BTH, VTH, NTH))
fastcounts_dni = np.array(get_highcounts_multi(dni_high,BTH, VTH, NTH))


Transpose_arr_dni = np.array([fastcounts_dni,slowcounts_dni]).T
maxcounts_dni = np.array([np.nanmax(Transpose_arr_dni[i]) for i in range(len(meancounts_dni))])
mincounts_dni = np.array([np.nanmin(Transpose_arr_dni[i]) for i in range(len(meancounts_dni))])
span_dni = maxcounts_dni-mincounts_dni
err_dni = span_dni/2
center_dni = maxcounts_dni-err_dni

#TEST
plt.bar(x_len,meancounts_dni)
plt.errorbar( x_len, center_dni,yerr=err_B ,color="k" , fmt='none')
plt.yscale('log')
plt.xticks(x_len,labels)



#%%
#THIS IS A CHECK 


print(fr"Low Speed Counts:{slowcounts} Low dni : {slowcounts_dni} LOW vmag : {slowcounts_vmag}" )
print(fr"Low Speed Counts:{slowcounts} Low dni : {slowcounts_dni} LOW vmag : {slowcounts_vmag}" )
print('Counts:',meancounts)

print(fr"========== SAINTY CHECK ===============")
if(BTH > 0.00 ):
	print("BTH Threshold is larger than 0")
else:
	print("BTH Threshold is smaller than 0")


if(VTH > 0.00 ):
	print("VTH Threshold is larger than 0")
else:
	print("VTH Threshold is smaller than 0")


if(NTH > 0.00 ):
	print("NTH Threshold is larger than 0")
else:
	print("NTH Threshold is smaller than 0")
	
avg_max_B = np.mean(maxcounts_B)
avg_min_B = np.mean(mincounts_B)

error_label_B = f"Error Bars Mean: (Low: -{avg_min_B:.2f}, Up: +{avg_max_B:.2f})"
print(fr" avg max : +{avg_max_B} and avg min  -{avg_min_B}")

#%%

# THIS CHANGING THRSHOLD PER VAR VTH ~ 0.0 BTH ~ 0.0 NTH ~ 0.0
labels = np.array(make_labels(d_windows)) if 'arange' in locals() else [f"W{i+1}" for i in range(len(d_windows))]
width = 0.25  
plt.figure(figsize=(14, 10))
plt.bar(x_len - width, meancounts_B, width=width, edgecolor='k', color="red", alpha=0.5, label=r"Magnetic field Fluctuation")
plt.errorbar(x_len - width, center_B, yerr=err_B, fmt='none', ecolor='k', elinewidth=2, capsize=4 , label="Error Bars")
plt.bar(x_len, meancounts_vmag, width=width, edgecolor='k', color="blue", alpha=0.5, label=r" Velocity Fluctuation")
plt.errorbar(x_len, center_vmag, yerr=err_vmag, fmt='none', ecolor='k', elinewidth=2, capsize=4)
plt.bar(x_len + width, meancounts_dni, width=width, edgecolor='k', color="pink", alpha=0.5, label=r"Density Fluctuation")
plt.errorbar(x_len + width, center_dni, yerr=err_dni, fmt='none', ecolor='k', elinewidth=2, capsize=4)
plt.xticks(x_len, labels,fontsize=20)
plt.xlabel(r"Scale Size ($R_E$)", fontsize=25)
plt.ylabel('Counts', fontsize=25)
plt.yscale('log')
plt.legend(fontsize=16)
plt.title(
	fr'Multi-Threshold ~ |$\delta N/N \geq${NTH_dni * 100 }|   |$\delta B/B \geq${BTH_bmag *100}|   |$\delta V/V \geq$ {VTH_vmag * 100}% |',
	fontsize=20)
plt.tight_layout()
plt.show()
#%%
threshold_mult = 0.05
bins = 50

mask_all_mult = [(dBmag_mean[i] >= threshold_mult) & (dvmag_mean[i] >= threshold_mult) & (dni_mean[i] >= threshold_mult) for i in range(len(dBmag))]
mask_db_and_dv = [(dBmag_mean[i] >= threshold_mult) & (dvmag_mean[i] >= threshold_mult) for i in range(len(dBmag))]
mask_db_and_ni = [(dBmag_mean[i] >= threshold_mult) & (dni_mean[i] >= threshold_mult) for i in range(len(dBmag))]
mask_dv_and_ni = [(dvmag_mean[i] >= threshold_mult) & (dni_mean[i] >= threshold_mult) for i in range(len(dBmag))]

# These are the actual data arrays after filtering for the mult condition
data_all = dBmag_mean[0][mask_all_mult[0]]
data_all_1 = dBmag_mean[1][mask_all_mult[1]]
data_all_2 = dBmag_mean[2][mask_all_mult[2]]
data_all_3 = dBmag_mean[3][mask_all_mult[3]]

# You still need to count the lengths of the filtered data arrays and put the results in a counts array
counts_all = np.array([len(data_all),len(data_all_1),len(data_all_2),len(data_all_3)])


# Do the same method to get counts_dbdv,counts_dbdn, and counts_dvdn

# 1) Get filtered data arrays using the appropriate mask
# 2) Collect the length of those arrays into a counts array
#
#
#

# Plotting
labels = make_labels(d_windows)
arr_x = np.arange(len(d_windows)-1)
plt.bar(arr_x,counts_all, label = 'All $\geq 5 \%$')
plt.xticks(arr_x, labels,fontsize=10)
plt.yscale('log')
plt.ylabel('Counts')
plt.xlabel('Scale Size ($R_E$)')
plt.legend()

print("arr_x len : ",len(arr_x))
print("labels : ",labels)
print("counts : ", counts_all)



#%%
# data_db_dv = dBmag_mean[0][mask_db_and_dv[0]]
# data_db_ni = dBmag_mean[0][mask_db_and_ni[0]]
# data_dv_ni = dvmag_mean[0][mask_db_and_ni[0]]



# data_db_dv_1 = dBmag_mean[1][mask_db_and_dv[1]]
# data_db_ni_1 = dBmag_mean[1][mask_db_and_ni[1]]
# data_dv_ni_1 = dvmag_mean[1][mask_db_and_ni[1]]


# data_db_dv_2 = dBmag_mean[2][mask_db_and_dv[2]]
# data_db_ni_2 = dBmag_mean[2][mask_db_and_ni[2]]
# data_dv_ni_2 = dvmag_mean[2][mask_db_and_ni[2]]


# data_db_dv_3 = dBmag_mean[3][mask_db_and_dv[3]]
# data_db_ni_3 = dBmag_mean[3][mask_db_and_ni[3]]
# data_dv_ni_3 = dvmag_mean[3][mask_db_and_ni[3]]






# labels_ax = np.array(make_labels(d_windows)) if 'arange' in locals() else [f"W{i+1}" 
# 																		for i in range(len(d_windows))]


# plt.figure(figsize=(8, 5))
# # plt.hist(data_all, bins=bins, alpha=0.5, label='All >= threshold')
# # plt.hist(data_all_1, bins=bins, alpha=0.5, label='All_1 >= threshold')
# # # plt.hist(data_db_dv, bins=bins, alpha=0.5, label='dB & dv >= threshold')
# # # plt.hist(data_db_ni, bins=bins, alpha=0.5, label='dB & ni >= threshold')

# # # plt.hist(mask_all_mult,bins=bins)
# # # plt.hist(mask_db_and_dv,bins=bins)
# # # plt.hist(mask_db_and_ni,bins=bins)
# # # plt.hist(data_dv_ni,bins=bins)
# plt.bar(arr_x,data_all)
# plt.yscale('log')
# # plt.xlim(-1, 1e5)
# # plt.legend()
# plt.ylabel('Coutns')
# plt.show()


# plt.hist(plt.hist(dvmag_mean[0][mask_dv_and_ni[0]],bins=bins))
#%%
#%%
Muiti_Threshold = 0.05
#%%
counts_db_mask = get_counts(dBmag_mean, threshold)
counts_dv_mask  = get_counts(dvmag_mean, threshold)
counts_dni_mask   = get_counts(dni_mean, threshold)
counts_dBvecs_mask = get_counts(dBvecs_mean, threshold)
counts_dvvecs_mask  = get_counts(dvvecs_mean, threshold)

db_counts   = np.array(counts_db_mask)
dv_counts   = np.array(counts_dv_mask)
dni_counts  = np.array(counts_dni_mask)

bins = np.logspace(np.log10(Muiti_Threshold), np.log10(1.0), 15)



mask_Bmag_Vmag = []

mask_Bmag_dni = []

mask_vmag_Dni = []

for i in range(len(dBmag_mean)):
	mask_b_v = (dBmag_mean[i] >= 
	Muiti_Threshold) & (dvmag_mean[i] >= Muiti_Threshold)


	mask_b_d = (dBmag_mean[i] >= 
	Muiti_Threshold) & (dni_mean[i] >= Muiti_Threshold)

	mask_v_d = (dvmag_mean[i] >= 
	Muiti_Threshold) & (dni_mean[i] >= Muiti_Threshold)


	
	mask_Bmag_Vmag.append(mask_b_v)
	mask_Bmag_dni.append(mask_b_d)
	mask_vmag_Dni.append(mask_v_d)

#%%
#test cell
print(len(mask_Bmag_Vmag))
print(len(mask_vmag_Dni)) 
print(len(mask_Bmag_dni))

j = sum(mask_Bmag_Vmag)
e = sum(mask_vmag_Dni)
r = sum(mask_Bmag_dni)

print(len(j))
print(len(e))
print(len(r))

#%%
m = mask_Bmag_Vmag
k = mask_Bmag_dni
n = mask_vmag_Dni

percent_bins = 10
bins = percent_bins 


plt.hist(dBmag_mean[0][m[0]], histtype='step', color='navy', bins=bins, label=fr'4 - 10 $R_E$ (counts {(m[0].sum())})')
plt.hist(dBmag_mean[1][m[1]], histtype='step', color='blue', bins=bins, label=fr'10 - 100 $R_E$ (counts {(m[1].sum())})')
plt.hist(dBmag_mean[2][m[2]], histtype='step' , color = 'brown' ,bins=bins,label=fr'100 - 1000 $R_E$ (counts {(m[2].sum())})')
plt.hist(dBmag_mean[3][m[3]], histtype='step' , color = 'green' ,bins=bins,label=fr'1000 - 10000 $R_E$ (counts {(m[3].sum())})')
plt.ylabel("Counts above Threshold ", fontsize='14')
#\geq$ Latex >=
plt.xlabel(fr"$\Delta$ B/B AND Vmag $\geq$ {Muiti_Threshold * 100}")
plt.ylim(1,1e5)
plt.xlim(0.05,1)
plt.yscale('log')
plt.legend()
plt.show()


plt.hist(dvmag_mean[0][n[0]], histtype='step', color='navy', bins=bins, label=fr'4 - 10 $R_E$ (counts {(n[0].sum())})')
plt.hist(dvmag_mean[1][n[1]], histtype='step', color='blue', bins=bins, label=fr'10 - 100 $R_E$ (counts {(n[1].sum())})')
plt.hist(dvmag_mean[2][n[2]], histtype='step' , color = 'brown' ,bins=bins,label=fr'100 - 1000 $R_E$ (counts {(n[2].sum())})')
plt.hist(dvmag_mean[3][n[3]], histtype='step' , color = 'green' ,bins=bins,label=fr'1000 - 10000 $R_E$ (counts {(n[3].sum())})')
plt.ylabel("Counts above Threshold", fontsize='14')
#\geq$ Latex >=
plt.xlabel(fr"$\Delta$ V/V AND DNI $\geq$ {Muiti_Threshold * 100}")
plt.ylim(1,1e5)
plt.xlim(0.05,1)
plt.yscale('log')
plt.legend()
plt.show()



plt.hist(dBmag_mean[0][k[0]], histtype='step', color='navy', bins=bins, label=fr'4 - 10 $R_E$ (counts {(k[0].sum())})')
plt.hist(dBmag_mean[1][k[1]], histtype='step', color='red', bins=bins, label=fr'10 - 100 $R_E$ (counts {(k[1].sum())})')
plt.hist(dBmag_mean[2][k[2]], histtype='step'  ,bins=bins,label=fr'100 - 1000 $R_E$ (counts {(k[2].sum())})')
plt.hist(dBmag_mean[3][k[3]], histtype='step'  ,bins=bins,label=fr'1k - 10k $R_E$ (counts {(k[3].sum())})')
plt.hist(dBmag_mean[4][k[4]], histtype='step'  ,bins=bins,label=fr'1k - 10k $R_E$ (counts {(k[3].sum())})')
plt.ylabel("Counts above Threshold", fontsize='14')
#\geq$ Latex >=
plt.xlabel(fr"$\Delta$ B/B AND Desnity $\geq$ {Muiti_Threshold * 100}")
plt.ylim(1,1e5)
plt.xlim(0.05,1)
plt.yscale('log')
plt.legend()
plt.show()

#%%
#ADD THE KNOWN threshold - null cond as no threshold
Bthreshold = 0.05
vthreshold = 0.05
threshold_angle = 0.05


# Set number of bins (50 seems fine)
bins = 50

# Set your mask to filter the data  
# Right now its set up to exclude all data that doesn't meet both thresholds
mask_all = [(dBmag_mean[i] >= threshold_angle) & (dvmag_mean[i] >= threshold_angle) & 
			(dni_mean[i] >= vthreshold) for i in range(len(dBmag))]


mask_B = [(dBmag_mean[i] >= Bthreshold) & (dvmag_mean[i] >= vthreshold) for i in range(len(dBmag))]

mask_ni = [(dni_mean[i] >= vthreshold) for i in range(len(dBmag))]

mask_v = [(dvmag_mean[i] >= vthreshold) for i in range(len(dBmag))]



#=========================

# Histograms, not filled in so we can see all of them 
# But change anything around as is convenient
#one with no mask has a doted line as its style 

plt.hist(dB_angles[0],bins=bins,histtype='step',color='black' ,linestyle=(0,(3,5)))
plt.hist(dB_angles[0][mask_all[0]],bins=bins,histtype='step',color='black', label = '4-10 $R_E$')

plt.hist(dB_angles[1][mask_all[1]],bins=bins,histtype='step',color = 'green', label = '10-100 $R_E$')
plt.hist(dB_angles[1],bins=bins,histtype='step',color='green' ,linestyle=(0,(3,5)))


plt.hist(dB_angles[2][mask_all[2]],bins=bins,histtype='step',color='blue', label = '100-1k $R_E$')
plt.hist(dB_angles[2],bins=bins,histtype='step',color='blue',linestyle=(0,(3,5)))

plt.hist(dB_angles[3][mask_all[3]],bins=bins,histtype='step',color='violet', label = '1k-10k $R_E$')
plt.hist(dB_angles[3],bins=bins,histtype='step',color='violet',linestyle=(0,(3,5)))

plt.xlabel(fr'$\theta_B$ (degrees)' + f' \n MASK_B ALL')
plt.ylabel('Counts')
plt.yscale('log')
plt.ylim(1,1e6)
plt.legend(loc='upper right')

#%%


plt.hist(dB_angles[0],bins=bins,histtype='step',color='royalblue' ,linestyle=(0,(3,5)))
plt.hist(dB_angles[0],bins=bins,histtype='step',color='black' ,linestyle=(0,(3,5)))
plt.hist(dB_angles[0][mask_all[0]],bins=bins,histtype='step',color='black', label = '4-10 $R_E$')

plt.hist(dB_angles[1][mask_all[1]],bins=bins,histtype='step',color = 'green', label = '10-100 $R_E$')
plt.hist(dB_angles[1],bins=bins,histtype='step',color='green' ,linestyle=(0,(3,5)))
plt.xlabel(fr'$\theta_B$ (degrees)' + f' \n For scale sizes 4----100 $R_E$')
plt.ylabel('Counts')
plt.yscale('log')
plt.ylim(1,1e6)
plt.legend(loc='upper right')
#%%

plt.hist(dB_angles[2][mask_all[2]],bins=bins,histtype='step',color='blue', label = '100-1k $R_E$')
plt.hist(dB_angles[2],bins=bins,histtype='step',color='blue',linestyle=(0,(1,5)))

plt.hist(dB_angles[3][mask_all[3]],bins=bins,histtype='step',color='violet', label = '1k-10k $R_E$')
plt.hist(dB_angles[3],bins=bins,histtype='step',color='violet',linestyle=(0,(1,5)))

plt.xlabel(fr'$\theta_B$ (degrees)' + f' \n For scale sizes 100----10k $R_E$')
plt.title("All angles in ref to threshold ")
plt.ylabel('Counts')
plt.yscale('log')
plt.ylim(1,1e6)
plt.legend(loc='upper right')

#%%

plt.hist(dv_angles[0],bins=bins,histtype='step',color='black' ,linestyle=(0,(3,5)))
plt.hist(dv_angles[0][mask_all[0]],bins=bins,histtype='step',color='black', label = '4-10 $R_E$')

plt.hist(dv_angles[1][mask_all[1]],bins=bins,histtype='step',color = 'green', label = '10-100 $R_E$')
plt.hist(dv_angles[1],bins=bins,histtype='step',color='green' ,linestyle=(0,(3,5)))


plt.hist(dv_angles[2][mask_all[2]],bins=bins,histtype='step',color='blue', label = '100-1k $R_E$')
plt.hist(dv_angles[2],bins=bins,histtype='step',color='blue',linestyle=(0,(3,5)))

plt.hist(dv_angles[3][mask_all[3]],bins=bins,histtype='step',color='violet', label = '1k-10k $R_E$')
plt.hist(dv_angles[3],bins=bins,histtype='step',color='violet',linestyle=(0,(3,5)))
plt.xlabel(r'$\theta_v$ (degrees)' + f' \n THIS IS ALL%')
plt.ylabel('Counts')
plt.yscale('log')
plt.ylim(1,1e6)
plt.legend(loc='upper right')
#loc 'upper right' this is for the legnend() function 

#%%
plt.hist(dv_angles[0],bins=bins,histtype='step',color='black' ,linestyle=(0,(3,5)))
plt.hist(dv_angles[0][mask_all[0]],bins=bins,histtype='step',color='black', label = '4-10 $R_E$')

plt.hist(dv_angles[1][mask_all[1]],bins=bins,histtype='step',color = 'green', label = '10-100 $R_E$')
plt.hist(dv_angles[1],bins=bins,histtype='step',color='green' ,linestyle=(0,(3,5)))
plt.xlabel(fr'$\theta_V$ (degrees)' + f' \n 4-----100$R_E$')
plt.ylabel('Counts')
plt.yscale('log')
plt.ylim(1,1e6)
plt.legend(loc='upper right')
#%%
plt.hist(dv_angles[2][mask_all[2]],bins=bins,histtype='step',color='blue', label = '100-1k $R_E$')
plt.hist(dv_angles[2],bins=bins,histtype='step',color='blue',linestyle=(0,(3,5)))

plt.hist(dv_angles[3][mask_all[3]],bins=bins,histtype='step',color='violet', label = '1k-10k $R_E$')
plt.hist(dv_angles[3],bins=bins,histtype='step',color='violet',linestyle=(0,(3,5)))

plt.xlabel(fr'$\theta_V$ (degrees)' + f' \n 100-----10k$R_E$')
plt.ylabel('Counts')
plt.yscale('log')
plt.ylim(1,1e6)
plt.legend(loc='upper right')



#%%
plt.hist(dv_angles[0],bins=bins,histtype='step',color='black' ,linestyle=(0,(3,5)))
plt.hist(dv_angles[0][mask_all[0]],bins=bins,histtype='step',color='black', label = '4-10 $R_E$')

plt.hist(dv_angles[1][mask_all[1]],bins=bins,histtype='step',color = 'green', label = '10-100 $R_E$')
plt.hist(dv_angles[1],bins=bins,histtype='step',color='green' ,linestyle=(0,(3,5)))
plt.xlabel(fr'$\theta_V$ (degrees)' + f' \n For scale sizes 4----100 $R_E$')
plt.ylabel('Counts')
plt.yscale('log')
plt.ylim(1,1e6)
plt.legend(loc='upper right')

#%%
plt.hist(dv_angles[2][mask_all[2]],bins=bins,histtype='step',color='blue', label = '100-1k $R_E$')
plt.hist(dv_angles[2],bins=bins,histtype='step',color='blue',linestyle=(0,(3,5)))

plt.hist(dv_angles[3][mask_all[3]],bins=bins,histtype='step',color='violet', label = '1k-10k $R_E$')
plt.hist(dv_angles[3],bins=bins,histtype='step',color='violet',linestyle=(0,(3,5)))

plt.xlabel(fr'$\theta_V$ (degrees)' + f' \n For scale sizes 100----10k $R_E$')
plt.ylabel('Counts')
plt.yscale('log')
plt.ylim(1,1e6)
plt.legend(loc='upper right')




#%%



#%%
# B_angle_threshold = 20
# V_angle_threshold = 20

# # Get Angle Arrays
# angle_array_db = get_angles_t(t_windows,Bvecs)
# angle_array_vi = get_angles_t(t_windows,vivecs)

# # Get Counts of each above their defined thresholds
# counts_angles_db = get_counts(angle_array_db,B_angle_threshold) 
# counts_angles_vi = get_counts(angle_array_vi,V_angle_threshold) 

# # Binning & Plotting
# counts_angles_binned_db = aggregate_counts_by_bounds(x_midpoints, counts_angles_db,
# 							 target_edges)

# counts_angles_binned_vi = aggregate_counts_by_bounds(x_midpoints, counts_angles_vi,
# 							 target_edges)

# labels = make_labels(d_windows) 
# labels = np.array(labels)
# x = np.arange(len(labels))
# plt.figure(figsize=(14,5))
# plt.bar(x + 0.3 ,counts_angles_binned_db, width=0.3, 
# color="skyblue", edgecolor="black", label=fr'$\theta_B > {B_angle_threshold}^o$ Structures')
# plt.bar( x + 0.1 ,counts_angles_binned_vi, width=0.3, 
# color="pink", edgecolor="black", label=fr'$\theta_V > {V_angle_threshold}^o$ Structures')
# # plt.bar(label + 0.2 ,counts_angles_binned_ni, width=0.6, 
# # color="skyblue", edgecolor="black", label=fr'$\theta > {angle_threshold}^o$ Structures')
# plt.xticks(x, labels, rotation=45, ha='right')
# plt.xlabel(r"Scale Size ($R_E$)",fontsize=16)
# plt.xticks(x, labels)
# plt.ylabel("Counts" ,fontsize=16)
# plt.yscale('log')
# plt.ylim(1e0,1e6)
# plt.legend(fontsize=14)
# plt.show()
# # %%
# #THIS IS FOR EACH COMP 
# threshold = 0.40
# Bx = Bvecs[:,0]
# By = Bvecs[:,1]
# Bz = Bvecs[:,2]

# vx = vivecs[:,0]
# vy = vivecs[:,1]
# vz = vivecs[:,2]


# dBx = get_scaldeltas(t_windows, Bx)
# dBy = get_scaldeltas(t_windows, By)
# dBz = get_scaldeltas(t_windows, Bz)

# dvx = get_scaldeltas(t_windows, vx)
# dvy = get_scaldeltas(t_windows, vy)
# dvz = get_scaldeltas(t_windows, vz)


# counts_Bx = get_counts(dBx, threshold)
# counts_By = get_counts(dBy, threshold)
# counts_Bz = get_counts(dBz, threshold)

# counts_vx = get_counts(dvx, threshold)
# counts_vy = get_counts(dvy, threshold)
# counts_vz = get_counts(dvz, threshold)

# counts_dbx_binned = aggregate_counts_by_bounds(x_midpoints, counts_Bx, target_edges)
# counts_dby_binned = aggregate_counts_by_bounds(x_midpoints, counts_By, target_edges)
# counts_dbz_binned = aggregate_counts_by_bounds(x_midpoints, counts_Bz, target_edges)
# counts_dvx_binned = aggregate_counts_by_bounds(x_midpoints, counts_vx, target_edges)
# counts_dvy_binned = aggregate_counts_by_bounds(x_midpoints, counts_vy, target_edges)
# counts_dvz_binned = aggregate_counts_by_bounds(x_midpoints, counts_vz, target_edges)


# # d_windows=np.array([4,10,100,200,300,400,500,600,700,750,1000])


# labels = make_labels(d_windows) 
# labels = np.array(labels)
# x = np.arange(len(labels))


# #Plotting the dB/B components
# plt.figure(figsize=(14, 5))
# # x - 0.2 shifting bar to the left
# width = 0.16

# plt.bar(x - 0.1, counts_dbx_binned, width=width, label=r"Sw $\delta B_x/B_x$")
# plt.bar(x + 0.00, counts_dby_binned, width=width, label=r"Sw $\delta B_y/B_y$")
# plt.bar(x + 0.1, counts_dbz_binned, width=width, label=r"Sw $\delta B_z/B_z$")

# plt.xticks(x, labels)
# plt.title("Solar Wind Component Fluctuations")
# plt.xlabel(fr"Scale Size ($R_E$) Choosen Fliter: {threshold * 100}" "%" "\n" 
# 		   "Note: Bars are horizontally offset for visual clarity" )
# plt.ylabel("Structure Counts")
# plt.yscale('log')
# plt.ylim(1e3,1e6)
# plt.legend(fontsize= 15 , loc = "upper center" ,bbox_to_anchor=(0.5,1.02),ncol= 6)
# plt.show()



# #%%
# #Plotting the dv/v components
# plt.figure(figsize=(8, 4))
# # x - 0.2 shifting bar to the left
# width = 0.16

# plt.bar(x - 0.1, counts_dvx_binned, width=width, label=r"Sw $\delta V_x/V_x$")
# plt.bar(x + 0.00, counts_dvy_binned, width=width, label=r"Sw $\delta V_y/V_y$")
# plt.bar(x + 0.1, counts_dvz_binned, width=width, label=r"Sw $\delta V_z/V_z$")
# plt.xticks(x, labels)
# plt.title("$\delta v/v$ Components")
# plt.xlabel(fr"Scale Size ($R_E$) Choosen Fliter: {threshold * 100}" "%" "\n" 
# 		   "Note: Bars are horizontally offset for visual clarity" )
# plt.ylabel("Structure Counts")
# plt.yscale('log')
# plt.ylim(1e0,1e6)
# plt.legend(fontsize= 15 , loc = "upper center" ,bbox_to_anchor=(0.5,1.02),ncol= 6)
# plt.show()
# # %%

#


#%%


