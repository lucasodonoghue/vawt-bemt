import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

def bemt_model(N, c0, H, R, t, m, l, Nbst, Cd_strut, b, Uinf):
    # constants and set up 
    segment_size = np.pi / m  
    theta_up = np.arange(segment_size/2, np.pi, segment_size)  
    theta_down = 2 * np.pi - theta_up
    z_positions = np.linspace(0, 1, l)
    z2 = c0 * (1 - 0.25 * z_positions) #Tapering 25% - Alter as required
    tsr2 = np.linspace(0.5, 10, 5) #range of tip speed ratios
    k=1000 #number of increments
    a_values = np.linspace(-0.95, 0.95, k)
    
    #load airfoil data 
    file_path = Path(__file__).parent / "data" / "airfoils" / "NACA0018_Re1000000_Sheldahl_Klimas_1981.csv"  # NACA0018 at Re=1000000
    #file path for NACA0018 at Re=1000000 
    #Change file path and data as required
    # The file has a header and three columns (AoA_deg, Cl, Cd)
    data = np.loadtxt(file_path, delimiter=",", skiprows=1)
    aoa_deg = data[:, 0]   
    cl_values = data[:, 1]  
    cd_values = data[:, 2]  
    def get_airfoil_coefficients(AOA_rad):
        AOA_deg_val = np.degrees(AOA_rad)
        Cl = np.where(AOA_deg_val < 0,-np.interp(-AOA_deg_val, aoa_deg, cl_values),np.interp(AOA_deg_val, aoa_deg, cl_values))
        Cd = np.interp(np.abs(AOA_deg_val), aoa_deg, cd_values)
        return Cl, Cd
    
    
    Cxmom_values = []
    for a in a_values:
        if a < 0.4: 
            Cxmom = 4 * a * (1 - a)  
        elif a > 0.4:
            Cxmom = 0.86 + 1.56 * (a - 0.143)**2  
        Cxmom_values.append(Cxmom)
    Cxmom_values = np.array(Cxmom_values)
    
    AOA_ss=0.18 #static stall angle - change as required
    
    Cp_values = []
    a_found = np.zeros(len(theta_down))  
    
    for tsr in tsr2:
        print(tsr)
        Cq_total = 0
        # Loop over vertical sections (each section with a different chord length from z2)
        for idx, c in enumerate(z2):
            AR=H/c
            Cq = 0
            v = 0
            z=z_positions[idx]*H/2
            AOA_prev=0
            #upstream half cycle
            for theta in theta_up:
                V_rel = np.sqrt((((1-a_values)*Uinf*np.sin(theta))**2)+((tsr*Uinf+(1-a_values)*Uinf*np.cos(theta))**2))
                AOA = np.arctan(((1 - a_values) * np.sin(theta)) / ((1 - a_values) * np.cos(theta) + tsr))
                AOA_lift = np.arctan(((1 - a_values) * np.sin(theta)) / ((1 - a_values) * np.cos(theta) + tsr))
                AOA_drag = np.arctan(((1 - a_values) * np.sin(theta)) / ((1 - a_values) * np.cos(theta) + tsr))
                AOA_dot = ((AOA-AOA_prev)/((np.pi*R)/(m*tsr*Uinf)))*(180/np.pi)
                
                #dynamic stall correction
                for i in range(k):
                    if (AOA[i])>AOA_ss: 
                        if np.all(AOA_dot)>0: 
                            AOA_lift[i] = AOA_lift[i] - ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2)))*(np.pi/180)
                            AOA_drag[i] = AOA_drag[i] - ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2)))*(np.pi/180)
                        if np.all(AOA_dot)<=0:
                            AOA_lift[i] = AOA_lift[i] + ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2))/2)*(np.pi/180)
                            AOA_drag[i] = AOA_drag[i] + ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2))/2)*(np.pi/180)
                        if np.any(AOA_dot)<0 and np.any(AOA_dot)>0:
                            print('error')
                for i in range(k):
                    if AOA[i]<-AOA_ss:
                        if np.all(AOA_dot)>0: 
                            AOA_lift[i] = AOA_lift[i] + ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2)))*(np.pi/180)
                            AOA_drag[i] = AOA_drag[i] + ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2)))*(np.pi/180)
                        if np.all(AOA_dot)<=0:
                            AOA_lift[i] = AOA_lift[i] - ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2))/2)*(np.pi/180)
                            AOA_drag[i] = AOA_drag[i] - ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2))/2)*(np.pi/180)
                        if np.any(AOA_dot)<0 and np.any(AOA_dot)>0:
                            print('error')

                            
                
                Cl_airfoil, _ = get_airfoil_coefficients(AOA_lift)  
                Cl = Cl_airfoil * (AOA / AOA_lift)
                _, Cd_airfoil = get_airfoil_coefficients(AOA_drag)  
                Cd = Cd_airfoil
                
                #Finite aspect raitio correction
                Cl = Cl / (1 + (2 / AR))
                Cdi = (Cl**2) / (np.pi * AR)
                Cd+=Cdi

                Ct = Cl * np.sin(AOA) - Cd * np.cos(AOA)
                Cn = Cl * np.cos(AOA) + Cd * np.sin(AOA)
                Cxbemt_values = ((N * c) / (2 * np.pi * R)) * ((((1 - a_values) * np.sin(theta))**2) + ((tsr + (1 - a_values) * np.cos(theta))**2)) * (1 / abs(np.sin(theta))) * (Cn * np.sin(theta) - Ct * np.cos(theta))
                Cxbemt_values = np.array(Cxbemt_values)
    
                # Find intersection using sign change and linear interpolation
                diff_values = Cxbemt_values - Cxmom_values
                intersection_a = None
                for i in range(len(a_values) - 1):
                    if diff_values[i] * diff_values[i + 1] < 0:
                        a1, a2 = a_values[i], a_values[i + 1]
                        f1, f2 = diff_values[i], diff_values[i + 1]
                        intersection_a = a1 - f1 * (a2 - a1) / (f2 - f1)
                        break
                a_found[v] = intersection_a
                
                if intersection_a is None:
                    print('no intersection found at', theta, tsr)
                    continue
    
                # Calculation of Cq 
                AOA_found = np.arctan(((1 - intersection_a) * np.sin(theta)) / ((1 - intersection_a) * np.cos(theta) + tsr))
                
                V_rel_found = np.sqrt((((1-intersection_a)*Uinf*np.sin(theta))**2)+((tsr*Uinf+(1-intersection_a)*Uinf*np.cos(theta))**2))
                AOA_lift_found = np.arctan(((1 - intersection_a) * np.sin(theta)) / ((1 - intersection_a) * np.cos(theta) + tsr))
                AOA_drag_found = np.arctan(((1 - intersection_a) * np.sin(theta)) / ((1 - intersection_a) * np.cos(theta) + tsr))
                AOA_dot_found = ((AOA_found-AOA_prev)/((np.pi*R)/(m*tsr*Uinf)))*(180/np.pi)
                
                #dynamic stall correction
                if (AOA_lift_found)>AOA_ss: 
                    if AOA_dot_found>0: 
                        AOA_lift_found = AOA_lift_found - ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2)))*(np.pi/180)
                        AOA_drag_found = AOA_drag_found - ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2)))*(np.pi/180)
                    if AOA_dot_found<=0:
                        AOA_lift_found = AOA_lift_found + ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2))/2)*(np.pi/180)
                        AOA_drag_found = AOA_drag_found + ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2))/2)*(np.pi/180)
                if (AOA_lift_found)<-AOA_ss: 
                    if AOA_dot_found<-0: 
                        AOA_lift_found = AOA_lift_found + ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2)))*(np.pi/180)
                        AOA_drag_found = AOA_drag_found + ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2)))*(np.pi/180)
                    if AOA_dot_found<=0:
                        AOA_lift_found = AOA_lift_found - ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2))/2)*(np.pi/180)
                        AOA_drag_found = AOA_drag_found - ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2))/2)*(np.pi/180)                
                        
                Cl_airfoil, _ = get_airfoil_coefficients(AOA_lift_found)  
                Cl_found = Cl_airfoil * (AOA_found / AOA_lift_found)
                _, Cd_airfoil = get_airfoil_coefficients(AOA_drag_found)  
                Cd_found = Cd_airfoil


                #Finite aspect raitio correction
                Cl_found = Cl_found / (1 + (2 / AR))
                Cdi = (Cl_found**2) / (np.pi * AR)
                Cd_found+=Cdi
                
                #Tip loss correction 
                F=(2/np.pi)*np.arccos(np.exp(-((H/2-z)*N*tsr)/(R*(1-intersection_a))))

                Ct_found = (Cl_found * np.sin(AOA_found) - Cd_found * np.cos(AOA_found))*F
                Cq += ((N * c) / (2 * R)) * ((((1 - intersection_a) * np.sin(theta))**2) + ((tsr + (1 - intersection_a) * np.cos(theta))**2)) * (Ct_found / (2 * m))
                v += 1
            
            n = 0
            v = 0
            # Downstream half cycle
            for theta in theta_down:
                if a_found[n] is None:
                    a_found[n] = 0
                Uin = 1 - 2 * a_found[n]
                Uin = np.clip(Uin, 0.1, 2)

                
                V_rel = np.sqrt((((1-a_values)* Uin *Uinf*np.sin(theta))**2)+((tsr* Uin *Uinf+(1-a_values)*Uinf* Uin *np.cos(theta))**2))
                AOA = np.arctan(((1 - a_values) * Uin * np.sin(theta)) / ((1 - a_values) * Uin * np.cos(theta) + tsr))
                AOA_lift = np.arctan(((1 - a_values)* Uin * np.sin(theta)) / ((1 - a_values)* Uin * np.cos(theta) + tsr))
                AOA_drag = np.arctan(((1 - a_values)* Uin * np.sin(theta)) / ((1 - a_values)* Uin * np.cos(theta) + tsr))
                AOA_dot = ((AOA-AOA_prev)/((np.pi*R)/(m*tsr*Uinf)))*(180/np.pi)
                
                #dynamic stall correction
                for i in range(k):
                    if AOA[i]<-AOA_ss: 
                        if np.all(AOA_dot)>0: 
                            AOA_lift[i] = AOA_lift[i] + ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2)))*(np.pi/180)
                            AOA_drag[i] = AOA_drag[i] + ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2)))*(np.pi/180)
                        if np.all(AOA_dot)<=0:
                            AOA_lift[i] = AOA_lift[i] - ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2))/2)*(np.pi/180)
                            AOA_drag[i] = AOA_drag[i] - ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2))/2)*(np.pi/180)
                        if np.any(AOA_dot)<0 and np.any(AOA_dot)>0:
                            print('error')
                for i in range(k):
                    if (AOA[i])>AOA_ss: 
                        if np.all(AOA_dot)>0: 
                            AOA_lift[i] = AOA_lift[i] - ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2)))*(np.pi/180)
                            AOA_drag[i] = AOA_drag[i] - ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2)))*(np.pi/180)
                        if np.all(AOA_dot)<=0:
                            AOA_lift[i] = AOA_lift[i] + ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2))/2)*(np.pi/180)
                            AOA_drag[i] = AOA_drag[i] + ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot[i])/(2*V_rel[i])))**(1/2))/2)*(np.pi/180)
                        if np.any(AOA_dot)<0 and np.any(AOA_dot)>0:
                            print('error')                

                            
                
                Cl_airfoil, _ = get_airfoil_coefficients(AOA_lift)  
                Cl = Cl_airfoil * (AOA / AOA_lift)
                _, Cd_airfoil = get_airfoil_coefficients(AOA_drag)  
                Cd = Cd_airfoil
                
                #Finite aspect raitio correction
                Cl = Cl / (1 + (2 / AR))
                Cdi = (Cl**2) / (np.pi * AR)
                Cd+=Cdi

                Ct = Cl * np.sin(AOA) - Cd * np.cos(AOA)
                Cn = Cl * np.cos(AOA) + Cd * np.sin(AOA)
                Cxbemt_values = ((N * c) / (2 * np.pi * R)) * ((((1 - a_values)* Uin * np.sin(theta))**2) + ((tsr + (1 - a_values)* Uin * np.cos(theta))**2)) * (1 / abs(np.sin(theta))) * (Cn * np.sin(theta) - Ct * np.cos(theta))
                Cxbemt_values = np.array(Cxbemt_values)
    
                # Find intersection using sign change and linear interpolation
                diff_values = Cxbemt_values - Cxmom_values
                intersection_a = None
                for i in range(len(a_values) - 1):
                    if diff_values[i] * diff_values[i + 1] < 0:
                        a1, a2 = a_values[i], a_values[i + 1]
                        f1, f2 = diff_values[i], diff_values[i + 1]
                        intersection_a = a1 - f1 * (a2 - a1) / (f2 - f1)
                        break
                a_found[v] = intersection_a
                
                if intersection_a is None:
                    print('no intersection found at', theta, tsr)
                    continue
    
                # Calculation of Cq 
                AOA_found = np.arctan(((1 - intersection_a) * Uin * np.sin(theta)) / ((1 - intersection_a) * Uin* np.cos(theta) + tsr))
                
                V_rel_found = np.sqrt((((1-intersection_a)* Uin*Uinf*np.sin(theta))**2)+((tsr*Uinf+(1-intersection_a)*Uinf* Uin*np.cos(theta))**2))
                AOA_lift_found = np.arctan(((1 - intersection_a) * Uin * np.sin(theta)) / ((1 - intersection_a) * Uin* np.cos(theta) + tsr))
                AOA_drag_found = np.arctan(((1 - intersection_a) * Uin * np.sin(theta)) / ((1 - intersection_a) * Uin* np.cos(theta) + tsr))
                AOA_dot_found = ((AOA_found-AOA_prev)/((np.pi*R)/(m*tsr*Uinf)))*(180/np.pi)
                
                #dynamic stall correction
                if (AOA_lift_found)<-AOA_ss: 
                    if AOA_dot_found<-0: 
                        AOA_lift_found = AOA_lift_found + ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2)))*(np.pi/180)
                        AOA_drag_found = AOA_drag_found + ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2)))*(np.pi/180)
                    if AOA_dot_found<=0:
                        AOA_lift_found = AOA_lift_found - ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2))/2)*(np.pi/180)
                        AOA_drag_found = AOA_drag_found - ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2))/2)*(np.pi/180)
                if (AOA_lift_found)>AOA_ss: 
                    if AOA_dot_found>0: 
                        AOA_lift_found = AOA_lift_found - ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2)))*(np.pi/180)
                        AOA_drag_found = AOA_drag_found - ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2)))*(np.pi/180)
                    if AOA_dot_found<=0:
                        AOA_lift_found = AOA_lift_found + ((1.4-6*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2))/2)*(np.pi/180)
                        AOA_drag_found = AOA_drag_found + ((1-2.5*(0.06-(t/c)))*((abs((c*AOA_dot_found)/(2*V_rel_found)))**(1/2))/2)*(np.pi/180)   
                        
                        
                        
                Cl_airfoil, _ = get_airfoil_coefficients(AOA_lift_found)  
                Cl_found = Cl_airfoil * (AOA_found / AOA_lift_found)
                _, Cd_airfoil = get_airfoil_coefficients(AOA_drag_found)  
                Cd_found = Cd_airfoil

                #Finite aspect raitio correction
                Cl_found = Cl_found / (1 + (2 / AR))
                Cdi = (Cl_found**2) / (np.pi * AR)
                Cd_found+=Cdi
                
                #Tip loss correction 
                F=(2/np.pi)*np.arccos(np.exp(-((H/2-z)*N*tsr)/(R*(1-intersection_a)*Uin)))
                
                Ct_found = (Cl_found * np.sin(AOA_found) - Cd_found * np.cos(AOA_found))*F
                Cq += ((N * c) / (2 * R)) * ((((1 - intersection_a)* Uin * np.sin(theta))**2) + ((tsr + (1 - intersection_a)* Uin * np.cos(theta))**2)) * (Ct_found / (2 * m))
                v += 1
            
            # Average over vertical sections
            Cq_total += Cq / l

            
        
        Cp = Cq_total * tsr
        
        #supporting strut correction
        Cp-=Nbst*((b*tsr*Cd_strut)/(8*H)+(b*Cd_strut*tsr**3)/(8*H))
        
        Cp_values.append(Cp)
        
    plt.plot(tsr2, Cp_values, marker='o', linestyle='-', markersize=1)
    

    #plots
    plt.ylim(-0.03, 0.6)
    plt.xlabel(r'TSR ($\lambda$)')
    plt.ylabel(r'$C_p$')
    plt.title(r'Power Coefficient $C_p$ vs Tip Speed Ratio ($\lambda$)')
    plt.grid()
    plt.show()


if __name__ == "__main__":
    # Input parameters for the VAWT 850 configuration
    bemt_model(N=2, c0=2, H=24.3, R=17.5, t=0.36, m=70, l=30, Nbst=2, Cd_strut=0.02, b=2, Uinf=8)
