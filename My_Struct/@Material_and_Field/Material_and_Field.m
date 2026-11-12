classdef Material_and_Field
    properties
        %--------------------
        %field parameters
        %--------------------
        dt;
        t;
        d0;
        om;
        dw;
        w;
        tau;
        E0;
        lambda_si;
        t_win_effect;
        t_start;
        t_end;
        t_range;
        % Et;
        % At;
        Ext;Eyt;
        Axt;Ayt;
        type_N;
        %--------------------
        %material
        %--------------------
        kx;ky;kz;
        dkx;
        coe_c;coe_v;coe_a;
        eg;

        ax;ay;az;




        %---------
        %MoS2
        %---------
        a;
        H_k;
        %with d ending means the imported data
        d_win;
        B;
        B_inv;
        Omega_dipole;
        Eps_0;
        Eps_0_bare;
        Eps_total;
        berry_connect;
       gauge_choice;
        v_x11;
        v_x12;
        v_x22;
        eta_x12;
        v_y11;
        v_y12;
        v_y22;
        eta_y12;

        v_sq;

        dx_mk;
        dy_mk;
        J_norm;
        K_norm;
         angle_pump;
         %load data
         kx_d;
         ky_d;
         etax_12_d;
         etay_12_d;
         v_x11_d;
         v_x22_d;
          v_x12_d;
         v_y11_d;
         v_y22_d;
         v_y12_d;
         Eps_d;
         delx;
 %deal with functiono handel
     renew_kt;
     dim;
    end

    methods 


              function obj=init_material(obj,C,M_name,N_mesh)
       
              switch M_name
         

                case 'ZnO'
                    obj.eg = 0.129.*C.Energy_si; 
                    obj.d0 = 3.64*C.r_si/15;  
                    % min bandgap for ZnO
                    delx_c = [0.089,-0.0814,-0.0024,-0.0048,-0.003].*C.Energy_si;                                                   % bandwidth along direction x, ZnO
                    delx_v=[-0.093,0.0705,0.02,-0.0012,0.0029].*C.Energy_si;
                    obj.ax = 5.32.*C.r_si; 

                    dely_c = [0.1147,-0.1147].*C.Energy_si;                                                   % bandwidth along direction x, ZnO
                    dely_v=[-0.0307,0.0307]*C.Energy_si;
                    obj.ay = 6.14.*C.r_si; 

                    delz_c = [0.0435,-0.0435].*C.Energy_si;                                                   % bandwidth along direction x, ZnO
                    delz_v=[-0.0059,0.0059]*C.Energy_si;
                    obj.az=9.83.*C.r_si; 
                    obj.coe_c={delx_c,dely_c,delz_c};
                    obj.coe_v={delx_v,dely_v,delz_v};
                    %-------------
                    %simpleband
                    %-------------
                    % obj.eg = 0.129.*C.Energy_si;                                       % min bandgap for ZnO
                    % obj.delx = 0.17*C.Energy_si;                                                   % bandwidth along direction x, ZnO
                    % obj.ax = 5.32.*C.r_si;                                             % length of unit cell along direction x, ZnO
                    % obj.d0 = 3.64*C.r_si;    



                    N=N_mesh;
                    obj.kx=linspace(-pi/obj.ax,pi/obj.ax,N+1);
                    obj.ky=0;%linspace(-pi/obj.ay,pi/obj.ay,201)';
                    obj.kz=0;

                    
            
                     obj.renew_kt=@ renew_kt_ZnO;
                     %the 4 is to count for the full BZ because 
                    %ky and kz and only take possitive part.
                    %for 3D k space
                    % obj.J_norm=4*(obj.kx(2)-obj.kx(1))*(obj.ky(2)-obj.ky(1))*(obj.kz(2)-obj.kz(1))/((2*pi)^3);
                    
                    %for 1D k space
                    obj.J_norm=(obj.kx(2)-obj.kx(1))/(2*pi);
                                                          



              case 'MoS2_2level'
                    obj.dim=2;
                    obj.a=3.16e-10;

        
                    coe_cc=[0*45,-0*35,0*30].*abs(C.e).*1e-3;
                    coe_vv=[0*50,0*60,0*10].*abs(C.e).*1e-3;
                    t12=0.4*abs(C.e);
                    eps1_v=@(kx,ky) 2.*coe_vv(1).*(cos(obj.a.*kx)+2*cos(sqrt(3)*obj.a*ky/2)*cos(obj.a*kx/2));
                    eps1_c=@(kx,ky) 2.*coe_cc(1).*(cos(obj.a.*kx)+2*cos(sqrt(3)*obj.a*ky/2)*cos(obj.a*kx/2));
                    eps2_v=@(kx,ky) 2.*coe_vv(2).*(cos(sqrt(3)*obj.a.*ky)+2*cos(3*obj.a*kx/2)*cos(obj.a*sqrt(3)*ky/2));
                    eps2_c=@(kx,ky) 2.*coe_cc(2).*(cos(sqrt(3)*obj.a.*ky)+2*cos(3*obj.a*kx/2)*cos(obj.a*sqrt(3)*ky/2));
                    eps3_v=@(kx,ky) 2.*coe_vv(3).*(cos(2*obj.a.*kx)+2*cos(obj.a*kx)*cos(obj.a*sqrt(3)*ky));
                    eps3_c=@(kx,ky) 2.*coe_cc(3).*(cos(2*obj.a.*kx)+2*cos(obj.a*kx)*cos(obj.a*sqrt(3)*ky));

                    % 
                    eps0_v=-0.9*abs(C.e);%-1.2*abs(C.e);
                    eps0_c=0.9*abs(C.e);%1.15*abs(C.e);

                    h1=@(kx,ky)  eps0_v+eps1_v(kx,ky)+eps2_v(kx,ky)+eps3_v(kx,ky);
                    h2=@(kx,ky)  eps0_c+eps1_c(kx,ky)+eps2_c(kx,ky)+eps3_c(kx,ky);
                    h0=@(kx,ky)  t12.*exp(-1i.*obj.a.*ky/sqrt(3))...
                           .*(1+2*cos(kx*obj.a/2)*exp(1i.*obj.a.*sqrt(3).*ky/2));


                    obj.H_k=@(kx,ky) [h1(kx,ky),h0(kx,ky);
                        conj(h0(kx,ky)),h2(kx,ky)];
                    obj.gauge_choice=[1,2];
 

                    %-----------------------------        
                    %define the mesh for either Monkhorst or K space
                    %-----------------------------  
                    %    ------%Monkhorst
                      N=N_mesh;
                      obj.d_win=2*pi/(sqrt(3)*obj.a);
                      mesh_k=linspace(-obj.d_win,obj.d_win,N);
                      obj.kx=mesh_k(1:end-1);
                      obj.ky=mesh_k(2:end);


                      obj.kz=0;
                      obj.dx_mk=obj.kx(2)-obj.kx(1);
                      obj.dy_mk=obj.ky(2)-obj.ky(1);
             
                      obj.B= [sqrt(3)/2,-sqrt(3)/2;1/2,1/2];  
                      obj.B_inv=inv(obj.B);
                      obj.J_norm=det(obj.B)*(obj.kx(2)-obj.kx(1))*(obj.ky(2)-obj.ky(1))/((2*pi)^2);
                       %-----------------------------  
                       %------%K space
                        % N_mesh=500;
                        % d_winx=1.5*(4*pi/obj.a/3);
                        % d_winy=4*pi/(sqrt(3)*obj.a);
                        % obj.kx=linspace(-d_winx,d_winx,N+1);
                        % obj.ky=linspace(-d_winy,d_winy,N+1);
                        % obj.B= [1,0;0,1];  
                        % obj.B_inv=inv(obj.B);
                        % 
                        % obj.J_norm=(1/4)*(obj.kx(2)-obj.kx(1))*(obj.ky(2)-obj.ky(1))/((2*pi)^2);
                       %-----------------------------  
     

                       obj.renew_kt=@ renew_kt_MoS2_analytic;
    


              case 'MoS2_2level_k'
                    obj.dim=2;
                    obj.a=3.16e-10;
                    obj.d_win=2*pi/(sqrt(3)*obj.a);
        
                    coe_cc=[0*45,-0*35,0*30].*abs(C.e).*1e-3;
                    coe_vv=[0*50,0*60,0*10].*abs(C.e).*1e-3;
                    t12=0.4*abs(C.e);
  
                    % 
                    eps0_v=-0.9*abs(C.e);%-1.2*abs(C.e);
                    eps0_c=0.9*abs(C.e);%1.15*abs(C.e);

                    h1=@(kx,ky)  eps0_v;
                    h2=@(kx,ky)  eps0_c;
                    h0=@(kx,ky)  t12.*exp(-1i.*obj.a.*ky/sqrt(3))...
                           .*(1+2*cos(kx*obj.a/2)*exp(1i.*obj.a.*sqrt(3).*ky/2));


                    obj.H_k=@(kx,ky) [h1(kx,ky),h0(kx,ky);
                        conj(h0(kx,ky)),h2(kx,ky)];
                    obj.gauge_choice=[1,2];
 

                    %-----------------------------        
                    %define the mesh for  K space
                    %-----------------------------  
   

                       %-----------------------------  
                       %------%K space
                        N=N_mesh;%251;
                        d_winx=1.5*(4*pi/obj.a/3);
                        d_winy=4*pi/(sqrt(3)*obj.a);

                        obj.kx=linspace(-d_winx,d_winx,N);
                        obj.ky=linspace(-d_winy,d_winy,N);
                        obj.B= [1,0;0,1];  
                        obj.B_inv=inv(obj.B);

                        obj.J_norm=(1/4)*(obj.kx(2)-obj.kx(1))*(obj.ky(2)-obj.ky(1))/((2*pi)^2);
                       %-----------------------------  
     

                       obj.renew_kt=@ renew_kt_MoS2_analytic;
    
              end

    
                       obj.v_x11=zeros(size(obj.t_range));
                       obj.v_x12=zeros(size(obj.t_range));
                       obj.v_x22=zeros(size(obj.t_range));
                       obj.v_y11=zeros(size(obj.t_range));
                       obj.v_y12=zeros(size(obj.t_range));
                       obj.v_y22=zeros(size(obj.t_range));
                       obj.eta_x12=zeros(size(obj.t_range));
                       obj.eta_y12=zeros(size(obj.t_range));
                       obj.berry_connect=zeros(size(obj.t_range));
                       obj.Omega_dipole=zeros(size(obj.t_range));
                       obj.Eps_0=zeros(size(obj.t_range));
                       obj.Eps_0_bare=zeros(size(obj.t_range));

                       %normalization occurs when the 
                       %1---   dkx dky /V_bz
                       %2---   delt(B)dbx dby/V_bz
                       %the integration of 1*dkxdky an 1*delt(B)dbx dby are equal
                       %which is the area of the BZ. For a orthogonal lattix, kx*ky
                       %is directly the area. For skewed lattice there is a del(B)
                       %but delt(B) and V_bz cancel out and the N_kx,N_ky
                       %is just right. 
    
                      obj.K_norm=length(obj.kx)*length(obj.ky)*length(obj.kz);
                          
         end







    end 
end