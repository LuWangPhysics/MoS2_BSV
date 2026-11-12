function MF=renew_kt_ZnO(MF,C,kx_iter,ky_iter)

      kz_iter=1;

       Ax=MF.Axt(MF.t_range);
       Ay=MF.Ayt(MF.t_range);

      
        Ktx = MF.kx(kx_iter)+abs(C.e).*Ax./C.hbar;
        Kty = MF.ky(ky_iter)+abs(C.e).*Ay./C.hbar;

        % 
        % MF.Eps_0=MF.eg;
        %  Ev=0;
        %  MF.v_x11=0;
        % for i_iter=1:length(MF.delx)
        %          MF.Eps_0=MF.Eps_0+MF.delx(i_iter).*(1-cos(Ktx.*i_iter.*MF.ax));
        %          MF.v_x11=MF.v_x11+MF.ax.*i_iter.*MF.delx(i_iter).*sin(Ktx.*i_iter.*MF.ax)./C.hbar;
        % end
        % MF.v_x22=-MF.v_x11;

    Ec=MF.eg;
    Ev=0;
    MF.coe_a={Ktx*MF.ax,MF.ky(ky_iter).*MF.ay,MF.kz(kz_iter).*MF.az};
    for i_d=1:length(MF.coe_c)
        for i_iter=1:length(MF.coe_c{i_d})
        Ec=Ec+MF.coe_c{i_d}(i_iter).*cos((i_iter-1).*MF.coe_a{i_d});
        Ev=Ev+MF.coe_v{i_d}(i_iter).*cos((i_iter-1).*MF.coe_a{i_d});

        end
    end
          
        %current related parameters, not time dependent
        MF.v_x11=0;
        MF.v_x22=0;
        for i_iter=1:length(MF.coe_c{1})
        MF.v_x22=MF.v_x22-MF.coe_c{1}(i_iter).*(i_iter-1)*MF.ax.*sin((i_iter-1).*Ktx.*MF.ax)./C.hbar;
        MF.v_x11=MF.v_x11-MF.coe_v{1}(i_iter).*(i_iter-1)*MF.ax.*sin((i_iter-1).*Ktx.*MF.ax)./C.hbar;
        end

      MF.Eps_0=Ec-Ev;

    
%only for x polarized
         
        d=MF.eg.*MF.d0./MF.Eps_0;
        MF.Omega_dipole=2*C.q.*MF.Ext(MF.t_range).*d;                               
        MF.Eps_total=  sqrt(MF.Eps_0.^2 +abs(MF.Omega_dipole).^2 );
        %---------------------------------------------


        MF.v_x12=1i*MF.eg.*d/C.hbar;
        MF.eta_x12=d;
        % MF.eta_y12=zeros(size(MF.eta_x12));
        % 
        % MF.v_y11=0;
        % MF.v_y22=0;
        % MF.v_y12=0;
        theta_sq=0;
       %with time dependent v_eff
        MF.v_sq=(MF.v_x22-MF.v_x11)*cos(theta_sq)+sin(theta_sq)*(MF.v_y22-MF.v_y11);

end