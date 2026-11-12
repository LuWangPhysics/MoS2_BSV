function [f,jv_f_out,jp_f_out,J_value_order]=plot_J_total_pv(obj,E,R, n_order,theta_observe)
            t=E.t(E.t_start:(E.t_start+length(R.rho_2)-1));
            D_x={R.J_xy_no_t_s(3,:),...
                      R.J_xy_no_t_s(5,:)};
            D_y={R.J_xy_no_t_s(4,:),...
                      R.J_xy_no_t_s(6,:)};

            name_arr={ 'No BSV ', 'BSV'}; 
             %save as non pv, thermal pv, sq pv
            J_value_order=zeros(2*length(D_x),length(n_order));
           figure(Name='Jp,Jv')
            for i_iter=1:length(D_x)
   %                
                      jp=cos(theta_observe).*D_x{i_iter}+sin(theta_observe).*D_y{i_iter};
                      %jp=jp.*R.squeeze_filter;
                   
                      jv=-sin(theta_observe).*D_x{i_iter}+cos(theta_observe).*D_y{i_iter};
                      %jv=jv.*R.squeeze_filter;
              
                      dt=t(2)-t(1);
                      f=linspace(-1/(2*dt),1/(2*dt),length(t));
                      df=1/dt/length(t);

  
                      p1=subplot(1,2,1)
                      jp_f=fftshift(fft(ifftshift(jp)))./(length(t)*df);
          
                      hold(p1,'on')
                      plot(p1,f./(E.om/(2*pi)),abs(jp_f))
                      set(gca, 'YScale', 'log')
                      title([ 'p'])
                      xlabel('Harmonics orders')
                      xlim([0,20])
           
                      p2=subplot(1,2,2)
                      jv_f=fftshift(fft(ifftshift(jv)))./(length(t)*df);
                      hold(p2,'on')
                      plot(p2,f./(E.om/(2*pi)),abs(jv_f))
                     set(gca, 'YScale', 'log')
                      title([ 'v'])
                      xlabel('Harmonics orders')
                      xlim([0,20])
                      %i_iter=2 output the heatbath
                      if i_iter==2
                          jv_f_out=jv_f;
                          jp_f_out=jp_f;
                      end
                     f_location=fix(length(f)/2)+fix(n_order.*E.om/(2*pi*df));
                 
                     for f_iter=1:length(n_order)
                          J_value_order(2*i_iter-1,f_iter)=jp_f(f_location(f_iter));
                          J_value_order(2*i_iter,f_iter)=jv_f(f_location(f_iter));
                     end

                     
	 end

legend([name_arr]);
                         if obj.save_flag==1
                           h = gcf; % gcf returns the handle to the current figure
                           savefig(h, [obj.save_str   'J_spec_pv.fig']);
                           %  save([obj.save_str  '_E_harmonic_orders_value_pv.mat'],"I_value"); 
                           % save([obj.save_str  '_E_harmonic_orders.mat'],"n_order"); 
                       end
        end
