classdef Rho
properties 

    rho_2;
    rho_2_s;
    rho_2_no_heat;
    J_t;
    int_t1_arr;
    hbar;
    q;

    J_E_t_tau;
    J_exp_squeeze;


    N_rho;
    N_t;
    Norm_k;

    rho_k;
    rho_k_no;

    j_thermal_intra;
    j_thermal_inter;
    j_no_bath_intra;
    j_no_bath_inter; 
    j_s_k;
    j_t_k;
    j_no_k;
     j_s_intra;
    j_s_inter;
   J_xy_no_t_s;
    J_norm;
    rho_k_s;
    %all functions declear
   magic_operation;
   magic_operation_squeeze;
   squeeze_om_factor;
   squeeze_E;
   squeeze_filter;

end
  methods
            function obj=init(obj,J_t,MF,C,s_w,s_E)


              obj.N_rho= MF.t_end-MF.t_start+1;
              if mod(length(MF.t),2)==0
                  obj.N_t=fix(length(MF.t)/2)+1; 
              else
                  obj.N_t=fix(length(MF.t)/2)+2;
              end

              obj.rho_2=zeros(1,obj.N_rho);
              obj.rho_2_s=zeros(1,obj.N_rho);
              obj.rho_2_no_heat=zeros(1,obj.N_rho);
              obj.J_xy_no_t_s=zeros(6,obj.N_rho);

              obj.j_thermal_intra=0;
              obj.j_thermal_inter=0;
              obj.j_s_intra=0;
              obj.j_s_inter=0;
              obj.j_no_bath_intra=0;
              obj.j_no_bath_inter=0;
              %here the 2 is the spin degeneracy!
              obj.squeeze_om_factor=s_w;
              obj.squeeze_E=s_E;
       
              obj.J_t=J_t;
              %here for squeezed pulse the exp(J_exp*v^2)=J_t the
              %log(0)=-inf is to make sure the J(t) not needed arrary parts
              %goes to zero
              obj.J_exp_squeeze=zeros(obj.N_rho,obj.N_rho);%+log(0);
              obj.J_E_t_tau=diag(ones(1,obj.N_rho).*0.5);
              obj.squeeze_filter=exp(-0.*(MF.t(MF.t_range).^2./(2.*MF.tau)^2).^6);
              obj.hbar=C.hbar;
              obj.q=C.q;

          end
         


         
    end
end