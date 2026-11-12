function obj=init_field(obj,C,E0,pump_theta,E_name,lambda_0)
        obj.angle_pump=pump_theta; 
        obj.E0 = E0;                                                       % peak electric field strength     
        obj.lambda_si=lambda_0;
        obj.om = C.c*(2*pi/obj.lambda_si);                                 % circular frequency; 0.057 [at.u.] approx 800nm
        obj.tau=30e-15;%160e-15/sqrt(2*log(2));%30e-15;                                                    %pulse duration 

       
         % t_lim=12.5*obj.tau;
         % N_mesh=1.3;
         t_lim=6*obj.tau;%11.5*obj.tau;
         N_mesh=0.7;
        %the value decide to get which calculation methods
        obj.type_N=16000;
  
        obj.t = linspace(-t_lim,t_lim,N_mesh*8e3+1);                     % time vector                                          
        obj.dt = obj.t(2)-obj.t(1);    
        
        %this t_win has to be smller than 0.5*t_lim
        obj.t_win_effect=fix(t_lim/2.1/obj.dt);                            %effetive time windwo for ionizaiton 
        
        obj.dw=2*pi/obj.dt/length(obj.t);
        w_limit=length(obj.t).*obj.dw/2;
        obj.w=linspace(-w_limit,w_limit,length(obj.t));
        %make sure that the E field decay to zero
        filter_decay=exp(-0*(obj.t/(2*obj.tau)).^6);

        %------------------------------
        % circularly polarized
        %------------------------------    
        switch E_name

        %------------------------------
        %linearly polarized
        %------------------------------
        case 'linear'
        E_perturb=0*obj.E0.*exp(-(obj.t/obj.tau).^2).*cos(0.5*obj.om*obj.t);   
        Et=filter_decay.*obj.E0.*exp(-(obj.t/obj.tau).^2).*cos(obj.om*obj.t)+E_perturb;
        At=-cumtrapz(Et)*obj.dt; 
        obj.Ext=cos(obj.angle_pump).*Et;
        obj.Eyt=sin(obj.angle_pump).*Et;
        obj.Axt=cos(obj.angle_pump).*At;
        obj.Ayt=sin(obj.angle_pump).*At;

        case 'chirped'
        obj.tau=4e-15;
        %tau_eff=40fs
        GDD_phi2=0.4e-28;
        tau_eff=sqrt(obj.tau^2+(2*GDD_phi2)^2/obj.tau^2);
        phi_diff=0*pi/2;
        phase=exp(2i*GDD_phi2.*obj.t.^2./(obj.tau^2*tau_eff.^2));
        obj.Ext=real(filter_decay.*obj.E0.*exp(-(obj.t/tau_eff).^2).*exp(1i*obj.om*obj.t).*phase);
        obj.Eyt=0*real(filter_decay.*obj.E0.*exp(-((obj.t)/tau_eff).^2).*exp(1i*(obj.om*(obj.t)+phi_diff)).*phase);
        obj.Axt= -cumtrapz(obj.Ext)*obj.dt; 
        obj.Ayt= -cumtrapz(obj.Eyt)*obj.dt; 
        end

        %------------------------------
        %relevent range for calculation
        %------------------------------
        obj.t_start=fix(length(obj.t)/2)-obj.t_win_effect;
        obj.t_end=fix(length(obj.t)/2)+obj.t_win_effect;
        obj.t_range=obj.t_start:obj.t_end;
        


 end 

