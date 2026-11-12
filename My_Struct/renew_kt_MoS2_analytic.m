function MF=renew_kt_MoS2_analytic(MF,C,kx_iter,ky_iter)
        %the efield is rotated vs x axis by angle_m

        Ax=MF.Axt(MF.t_range);
        Ay=MF.Ayt(MF.t_range);
  %convert to cartisian coordiantes
        Kx = MF.kx(kx_iter)*MF.B(1,1)+MF.ky(ky_iter).*MF.B(1,2);
        Ky = MF.kx(kx_iter)*MF.B(2,1)+MF.ky(ky_iter).*MF.B(2,2);
       
        %the derivative is as if there is 500 mesh 
        ddx=MF.d_win/300;
        ddy=MF.d_win/300;
        %the periodic boundary of the calculation arry not the data array
        for t_iter=1:length(MF.t_range)
                  %prepare the derivative of the H_k
                  Ktx = Kx+abs(C.e).*Ax(t_iter)./C.hbar;
                  Kty = Ky+abs(C.e).*Ay(t_iter)./C.hbar;

                   Hkt=MF.H_k(Ktx,Kty);
                   Hkt_xp=MF.H_k(Ktx+ddx,Kty);
                   Hkt_xn=MF.H_k(Ktx-ddx,Kty);
                   Hkt_yp=MF.H_k(Ktx,Kty+ddy);
                   Hkt_yn=MF.H_k(Ktx,Kty-ddy);
  
                      [eigen_vec,eigen_value] = eig(Hkt);
                      eig_arr=sort(diag(eigen_value));
                      MF.Eps_0_bare(t_iter)=eig_arr(2)-eig_arr(1);
                  
                      eigen_vec=MF.gauge_fix(eigen_vec);       
                      dHx=(Hkt_xp-Hkt_xn)/(2*ddx*C.hbar);
                      dHy=(Hkt_yp-Hkt_yn)/(2*ddy*C.hbar);
                      MF.v_x11(t_iter)=real(MF.bra_ket_sum(eigen_vec(:,1),eigen_vec(:,1),dHx));
                      MF.v_x22(t_iter)=real(MF.bra_ket_sum(eigen_vec(:,2),eigen_vec(:,2),dHx));
                      MF.v_x12(t_iter)=MF.bra_ket_sum(eigen_vec(:,1),eigen_vec(:,2),dHx);
                      MF.v_y11(t_iter)=real(MF.bra_ket_sum(eigen_vec(:,1),eigen_vec(:,1),dHy));
                      MF.v_y22(t_iter)=real(MF.bra_ket_sum(eigen_vec(:,2),eigen_vec(:,2),dHy));
                      MF.v_y12(t_iter)=MF.bra_ket_sum(eigen_vec(:,1),eigen_vec(:,2),dHy);


                      %calculate berry connection 
                       [eigen_vecxp,~] = eig(Hkt_xp);
                       eigen_vecxp=MF.gauge_fix(eigen_vecxp);   
                       [eigen_vecxn,~] = eig(Hkt_xn);
                       eigen_vecxn=MF.gauge_fix(eigen_vecxn); 
                       dUx=(eigen_vecxp-eigen_vecxn)/(2*ddx);
                       etax11=real(1i*sum(conj(eigen_vec(:,1)).*dUx(:,1)));
                       etax22=real(1i*sum(conj(eigen_vec(:,2)).*dUx(:,2)));

                       [eigen_vecyp,~] = eig(Hkt_yp);
                       eigen_vecyp=MF.gauge_fix(eigen_vecyp);   
                       [eigen_vecyn,~] = eig(Hkt_yn);
                       eigen_vecyn=MF.gauge_fix(eigen_vecyn); 
                       dUy=(eigen_vecyp-eigen_vecyn)/(2*ddy);
                       etay11=real(1i*sum(conj(eigen_vec(:,1)).*dUy(:,1)));
                       etay22=real(1i*sum(conj(eigen_vec(:,2)).*dUy(:,2)));


                       MF.berry_connect(t_iter)=C.q.*(MF.Ext(MF.t_range(t_iter))*(etax22-etax11)+MF.Eyt(MF.t_range(t_iter))*(etay22-etay11));

                       % MF.eta_x12(t_iter)=1i*sum(conj(eigen_vec(:,1)).*dUx(:,2));
                       % MF.eta_y12(t_iter)=1i*sum(conj(eigen_vec(:,1)).*dUy(:,2));
                       
                
        end
        MF.Eps_0=MF.Eps_0_bare-MF.berry_connect;
       %remove very small noise
       d_v=1e-2;
       if max(abs(imag(MF.v_x12)))<d_v
           MF.v_x12=real(MF.v_x12);
       end
       if max(abs(real(MF.v_x12)))<d_v
           MF.v_x12=imag(MF.v_x12);
       end
       if max(abs(imag(MF.v_y12)))<d_v
           MF.v_y12=real(MF.v_y12);
       end
       if max(abs(real(MF.v_y12)))<d_v
           MF.v_y12=imag(MF.v_y12);
       end

        MF.eta_x12=MF.v_x12./(1i*MF.Eps_0_bare/C.hbar);
        MF.eta_y12=MF.v_y12./(1i*MF.Eps_0_bare/C.hbar);
    


       MF.Omega_dipole=2*C.q.*(MF.Ext(MF.t_range).*MF.eta_x12+MF.Eyt(MF.t_range).*MF.eta_y12);
       MF.Eps_total=sqrt(MF.Eps_0.^2+abs(MF.Omega_dipole).^2);
        %---------------------------------------------
       %the velocity part for BSV is not time dependent!
       %---------------------------------------------

       theta_sq=0;
       %with time dependent v_eff
        MF.v_sq=(MF.v_x22-MF.v_x11)*cos(theta_sq)+sin(theta_sq)*(MF.v_y22-MF.v_y11);

end