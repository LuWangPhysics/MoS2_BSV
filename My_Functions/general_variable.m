function [V1,V2,int_eps_total, f1_HI]=general_variable(MF,C)
        
             V1=sqrt((MF.Eps_total+MF.Eps_0)./(2*MF.Eps_total));
             V2=-MF.Omega_dipole./sqrt(2*MF.Eps_total.*(MF.Eps_total+MF.Eps_0));
             %---------------------------------------
             %define the f_1 functin for integration
             %---------------------------------------

             f1=-1i.*MF.Omega_dipole./C.hbar./2;%-2*V2.*[diff(V1),V1(end)-V1(end-1)]./MF.dt;
             %---------------------------------------
             %perform the integration
             %---------------------------------------

             %make sure the right dimension is multiplied
             int_eps_total=cumtrapz(MF.Eps_total);
             f1_HI=f1.*exp(-1i*(MF.dt*int_eps_total./C.hbar));
end