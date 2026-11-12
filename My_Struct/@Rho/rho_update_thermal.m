function obj=rho_update_thermal(obj,MF,C,V1,V2,int_eps_total, f1_HI)

             dia_oper=obj.J_E_t_tau;
             dia_oper(1:(obj.N_rho+1):end)=1;
             first_int =(f1_HI*dia_oper).*MF.dt;
             dia_oper(1:(obj.N_rho+1):end)=0.5;
             first_int_nest=(f1_HI*dia_oper).*MF.dt;

             %first_int =(f1_HI*(obj.J_E_t_tau)).*MF.dt;
             int_temp=2.*real(cumtrapz(conj(f1_HI).*first_int_nest.*MF.dt));
             %for a given k
             obj.rho_k=abs(V1).^2.*int_temp+abs(V2).^2;
             obj.rho_2=obj.rho_2+obj.rho_k./MF.K_norm; 
             Ct=exp(1i*(MF.dt*int_eps_total./C.hbar)).*first_int;%+V1.*V2;

             %---------------------------------------------
             %no heat bath
             %---------------------------------------------          

             int_temp_no=abs(cumtrapz(f1_HI).*MF.dt).^2;
             obj.rho_k_no=abs(V1).^2.*int_temp_no+abs(V2).^2;
             obj.rho_2_no_heat=obj.rho_2_no_heat+obj.rho_k_no./MF.K_norm;
             Ct_no=exp(1i*(MF.dt*int_eps_total./C.hbar)).*cumtrapz(f1_HI).*MF.dt;


             v_arr={MF.v_x11,MF.v_x22,MF.v_x12;MF.v_y11,MF.v_y22,MF.v_y12};
          
             for d_iter=1:2
             %the 0 order is the same for all perturbations.    
             j0_intra=-C.e.*(v_arr{d_iter,1}.*V1.^2+abs(V2).^2.*v_arr{d_iter,2});
             j0_inter=-C.e.*(2.*real(V1.*V2.*conj(v_arr{d_iter,3})));
             %------------------------------------
             %heatbath
             %------------------------------------
             j1_intra=2*C.e.*(v_arr{d_iter,2}-v_arr{d_iter,1}).*real(V1.*conj(V2).*Ct);
             j1_inter=2.*C.e.*real(conj(v_arr{d_iter,3}).*V1.^2.*Ct-conj(v_arr{d_iter,3}).*V2.^2.*conj(Ct));
             j2_intra=C.e.*(v_arr{d_iter,2}-v_arr{d_iter,1}).*(V1.^2-abs(V2).^2).*int_temp;
             j2_inter=-4.*C.e.*real(V2.*V1.*conj(v_arr{d_iter,3})).*int_temp;

             j_intra=(j0_intra+j1_intra+j2_intra)*MF.J_norm.*obj.squeeze_filter;
             j_inter=(j0_inter+j1_inter+j2_inter)*MF.J_norm.*obj.squeeze_filter;

 
              if d_iter==1
             obj.j_t_k=j_intra+j_inter;
             obj.j_thermal_intra=obj.j_thermal_intra+j_intra;
             obj.j_thermal_inter=obj.j_thermal_inter+j_inter;

    
              end
             obj.J_xy_no_t_s(2+d_iter,:)=   obj.J_xy_no_t_s(2+d_iter,:)+j_intra+j_inter;

             end

       

           
      
          end