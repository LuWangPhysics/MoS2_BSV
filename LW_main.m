%Lulu's best code ever!
clear all;
restoredefaultpath;
addpath('My_Struct');
addpath('My_Functions');
addpath('My_Output');


% ========================== define constants==============================

C=Const;
C=C.init();
% ========================== material and driving laser parameters ========
MF=Material_and_Field;
%select between 'ZnO' and 'MoS2';
M_name='MoS2_2level';
 %select circular or linear
E_name='linear';
E0=3e9;
lambda_0=3.2e-6;


angle_arr=0;
s_E_arr=1;
s_iter=1;
N_mesh=41;



MF=MF.init_field(C,E0,angle_arr,E_name,lambda_0);
MF=MF.init_material(C,M_name,N_mesh);



f_range_p=fix((MF.t_end-MF.t_start)/2):(fix((MF.t_end-MF.t_start)/2)+1400);
Jp_store=zeros(length(angle_arr),length(f_range_p));
Jv_store=zeros(length(angle_arr),length(f_range_p));


% ========================== set-up decay =========

name_select='T2';
[Jt_FT,T2]=numerical_general_heat_bath(C,MF,name_select,M_name);
save_str=[name_select 'w0perturb_mesh' num2str(N_mesh) M_name 'BSV_f' num2str(s_iter)  '_E'  num2str(s_E_arr) '_E' num2str(E0/1e9) ...
      'Vpernm_angle' num2str((180*angle_arr/pi)) 'lambda'  num2str(lambda_0*1e6) 'T2_' num2str(T2*1e15) 'fs' ];
P=My_plot;
P=P.save(save_str);
% P=P.save('');
% =================== set-up matrix for different k =
tic



R=Rho;
R=R.init(Jt_FT,MF,C,s_iter,s_E_arr);
R=R.Jt_construct_heatbath(C,MF); 
%-------------------------------------------------
%plot the response functions for thermal and squeeze
%-------------------------------------------------

N_t=length(MF.t_start:MF.t_end);%17;
j_kxky_no=zeros(length(MF.kx),length(MF.ky),N_t);       
j_kxky_t=zeros(length(MF.kx),length(MF.ky),N_t);       
j_kxky_s=zeros(length(MF.kx),length(MF.ky),N_t);       

 
for ky_iter=1:length(MF.kx)
      for kx_iter=1:length(MF.ky)
        %----------------------------------------
        %renew the time dependent material
        %----------------------------------------
        MF=MF.renew_kt(MF,C,kx_iter,ky_iter);
        R=R.Jt_construct_squeeze(C,MF);  
        %----------------------------------------
        %calculate the ionization for a given k
        %----------------------------------------
        [V1,V2,int_eps_total, f1_HI]=general_variable(MF,C);
        R=R.rho_update_thermal(MF,C,V1,V2,int_eps_total, f1_HI);
        R=R.rho_update_squeeze(MF,C,V1,V2,int_eps_total, f1_HI);
        %only store the x direction

        j_kxky_t(kx_iter,ky_iter,:)=R.j_t_k;
        j_kxky_s(kx_iter,ky_iter,:)=R.j_s_k;

      end
end


P.plot_rho2(MF,R,C.T)
order_select=[4,5,6,7];
[f,jv_f,jp_f,J_value_order]=P.plot_J_total_pv(MF,R,order_select,MF.angle_pump);
P.j_kxky(MF,j_kxky_t,j_kxky_s,order_select);



