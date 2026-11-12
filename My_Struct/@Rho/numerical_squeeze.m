function re_exp=numerical_squeeze(obj,C,MF,t2_num,t1_arr)


tau=MF.tau;
dt=MF.t(2)-MF.t(1);


om_bsv=obj.squeeze_om_factor*MF.om;
om_pump=2*om_bsv;
chi2=7e-11;

%--------------------
%for 1om BSV
%--------------------
Ep_arr=[
10.05e10;%the 1nJ symmetric
% 7.95e10 %1nj
% 7.74e10 %0.5nj
% 7.04e10 %0.25nj
];
E_p=Ep_arr(obj.squeeze_E);

%-------------------------
%for multi frequencies
%squeezed
%-------------------------
om_limit=4/tau;
Nf=31;
w_s=(linspace(-om_limit,om_limit,Nf)+om_bsv)';
dw=w_s(2)-w_s(1);
w_i=(linspace(-om_limit,om_limit,Nf)+om_bsv);
[w_s2d,w_i2d]=meshgrid(w_s,w_i);


%--------------
%phase matching
%--------------
L=1.2e-5;
phi_disper=1;
deltaK_L=(L/2).*(w_s-w_i).*phi_disper./C.c;

%--------------------------
%define the modes of BSV
%--------------------------

r_ij=E_p.*chi2.*tau.*exp(-tau^2.*(w_i2d+w_s2d-om_pump).^2./4).*exp(-tau^2.*(w_i2d-w_s2d).^2./4)*dw;



cosh_2r=0.5.*(expm(2*r_ij)+expm(-2*r_ij));
sinh_2r=0.5.*(expm(2*r_ij)-expm(-2*r_ij));


%eventually M*c_mat t1_arr contract over
g_q_abs=2*sqrt(C.e^2*dw./(16*pi^2*C.c^3*C.hbar.*w_s*C.eps0));
%K dependent g_q
g_q_t1=MF.v_sq(1:length(t1_arr)).*g_q_abs.*exp(1i*w_s.*t1_arr);
v2_index=fix(t2_num-t1_arr(1)/dt)+1;
g_q_t2=MF.v_sq(v2_index).*g_q_abs.*exp(1i*w_s.*t2_num);
% v_cons=2e4;
% g_q_t1=v_cons.*g_q_abs.*exp(1i*w_s.*t1_arr);
% g_q_t2=v_cons.*g_q_abs.*exp(1i*w_s.*t2_num);

%phi_q=exp(1i*w_s.*t2_num)-exp(1i*w_s.*t1_arr);      
beta_q=g_q_t2-g_q_t1;
   
J_re=sum(conj(beta_q).*(cosh_2r*beta_q),1)+real(sum(conj(beta_q).*(sinh_2r*conj(beta_q)),1));
re_exp=exp(real(-J_re)./2);
end


