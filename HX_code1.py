import numpy as np
import pandas as pd
import math

# Load the Excel file
file_path = (r"C:\Users\emgba\OneDrive\Documents\MATLAB\exam\Experimental_data_processing.xlsx")  # Replace with the path to your Excel file
df = pd.read_excel(file_path, index_col=None, header=None)

#for plotting
import matplotlib.pyplot as plt

# Constants
coil_diameter = 68*(10**-3)
heat_exchange_area = 0.81 #in m^2
di = 5*(10**-3) #inner diameter of the coil
Rc = coil_diameter/2 #radius of coil
S = 96*(10**-3) #pitch
L = 0.956 #Flow length
D = 0.048 #Diameter of the pipe

#experimental data
valve_open = df[0].iloc[1:8]
water_flow_e = df[1].iloc[1:8]
pressure_drop_e = df[3].iloc[1:8]
water_in_temp_e = df[5].iloc[1:8]
water_out_temp_e = df[7].iloc[1:8]
steam_in_temp_e = df[20].iloc[1:8]
steam_out_temp_e = df[21].iloc[1:8]
density_at_temp_e = df[10].iloc[1:8] #find by equation
heatcap_at_temp_e = df[11].iloc[1:8] #find by equation
thermalcond_at_temp_e = df[12].iloc[1:8] #find by equation
thermalvisc_at_temp_e = df[13].iloc[1:8] #find by equation

#simulation data
water_flow_s = df[1].iloc[8:15] # in m3/hr
pressure_drop_s = df[3].iloc[8:15] #in Pa
pressure_drop_correct_s = (df[3].iloc[8:15])+700
water_in_temp_s = df[5].iloc[8:15].values
water_out_temp_s = df[7].iloc[8:15].values
steam_in_temp_s = df[20].iloc[8:15].values
steam_out_temp_s = df[21].iloc[8:15].values
density_at_temp_s = df[10].iloc[8:15] #should find by equation
heatcap_at_temp_s = df[11].iloc[8:15] #find by equation
thermalcond_at_temp_s = df[12].iloc[8:15] #find by equation
thermalvisc_at_temp_s = df[13].iloc[8:15] #find by equation

#average temp equation
av_temp_e=(water_in_temp_e+water_out_temp_e)/2
av_temp_s=(water_in_temp_s+water_out_temp_s)/2

#speed in m/s
speed_e=(water_flow_e/3600)/((math.pi/4)*(coil_diameter**2))
speed_s=(water_flow_s/3600)/((math.pi/4)*(coil_diameter**2))

#max temp difference
max_temp_e=steam_in_temp_e-water_out_temp_e
max_temp_s=steam_in_temp_s-water_out_temp_s

#min temp difference
min_temp_e=steam_out_temp_e-water_in_temp_e
min_temp_s=steam_out_temp_s-water_in_temp_s

#log av temperature difference
top_e = max_temp_e/min_temp_e
data_e = np.array(top_e, dtype=str)
clean_data_e = np.where(np.isin(data_e, ["N/A", "missing"]), "nan", data_e).astype(float)
log_values_e = (max_temp_e-min_temp_e)/np.log(clean_data_e)

top_s = max_temp_s/min_temp_s
data_s = np.array(top_s, dtype=str)
clean_data_s = np.where(np.isin(data_s, ["N/A", "missing"]), "nan", data_s).astype(float)
log_values_s = (max_temp_s-min_temp_s)/np.log(clean_data_s)

#Q=mcΔT
mass_flow_e=(water_flow_e/3600)*density_at_temp_e
Q_e=mass_flow_e*heatcap_at_temp_e*(water_out_temp_e-water_in_temp_e)
mass_flow_s=(water_flow_s/3600)*density_at_temp_s
Q_s=mass_flow_s*heatcap_at_temp_s*(water_out_temp_s-water_in_temp_s)
#print(Q_e, Q_s)???????->Q_s = weird values

#Reynolds number
Re_e=(density_at_temp_e*speed_e*coil_diameter)/thermalvisc_at_temp_e
Re_s=(density_at_temp_s*speed_s*coil_diameter)/thermalvisc_at_temp_s

#heat flow density
q_e=Q_e/heat_exchange_area
q_s=Q_s/heat_exchange_area

#Convective heat transfer coefficient
h_e=q_e/log_values_e
h_s=q_s/log_values_s

#Nusselt number
Nu_e=(h_e*coil_diameter)/thermalcond_at_temp_e
Nu_s=(h_s*coil_diameter)/thermalcond_at_temp_s

#Prandtl number
Pr_e = (heatcap_at_temp_e*thermalvisc_at_temp_e)/thermalcond_at_temp_e
Pr_s = (heatcap_at_temp_s*thermalvisc_at_temp_s)/thermalcond_at_temp_s

#UA = Q/ΔTlm
UA_e=Q_e/log_values_e
UA_s=Q_s/log_values_s
#1/UA
inv_UA_e=1/UA_e
inv_UA_s=1/UA_s

#1/Re
inv_Re_e=1/(Re_e**0.8)
inv_Re_s=1/(Re_s**0.8)

#Wilson-plot
plt.plot(inv_Re_e, inv_UA_e, marker="o", label="Experimental Data")
plt.plot(inv_Re_s, inv_UA_s, marker="x", label="Numerical Simulation")
plt.legend()
plt.ylabel("1/UA (m2K/W)")
plt.xlabel("1/Re**0.8")
plt.title("Wilson-plot")
plt.grid(True)
#plt.show()

#Dean number (De = Rei*(di/2*Rc)^0.5)
De_e=Re_e*(di/(2*Rc))**0.5
De_s=Re_s*(di/(2*Rc))**0.5

#Curvature ratio (CR = di/Rc)
CR=di/Rc
#Pitch Ratio
PR = S/di

#Darcy–Weisbach friction factor = 2*ΔP*D/(ρ*L*v^2)
f_e = (2*pressure_drop_e*D)/(density_at_temp_e*L*speed_e**2)
f_s = (2*pressure_drop_s*D)/(density_at_temp_s*L*speed_s**2)

#Corrected friction factor
fc_s = (2*pressure_drop_correct_s*D)/(density_at_temp_s*L*speed_s**2)

#Nusselt Fitted = A*Rei^m*Pr^n*De^p*CR^q
