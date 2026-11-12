function j_kxky_f_phase(kx,ky,a,om,t,j_data1)
%kx, ky is the momentum space mesh
%a is unit cell size in [m] si unit.
%om is the center angular frequency 2pi*f_0
%t is the time array
%j is the nonlinear current data j(dimention_kx,dimension_ky, dimention_t )
    
     
                 [Nx,Ny]=size(j_data1(:,1));
                 %---------------------------------------
                 %spectrum in kx,ky distribution
                 %---------------------------------------
                  dt=t(2)-t(1);
                  f=linspace(-1/(2*dt),1/(2*dt),length(t));
                  df=1/dt/length(t);
                  %here select which order of harmonic you want to loo %at
                  order_select=[3,4,5,6];
                  f_location=fix(length(f)/2)+fix(order_select.*om/(2*pi*df));
                  surf_temp=zeros(Nx,Ny,length(f_location)); 
                        


                    for x_iter=1:Nx
                              for y_iter=1:Ny

                                      jf=fftshift(fft(ifftshift(j_data1(x_iter,y_iter,:))))./(length(t)*df);                                        
                                      surf_temp(x_iter,y_iter,:)=jf(f_location);
                              end 
                    end

                    h1=figure('Name', 'with phase');
                    h2=figure('Name', 'amplitude');  
                    for p_iter=1:length(f_location)
              

                           % Map phase from [-pi, pi] → [0,1] for hue
                           hue = (angle(surf_temp(:,:,p_iter)) + pi) / (2*pi);      
                           color_amp=max(max(abs(surf_temp(:,:,p_iter))));
                            %you may need to adjust s_cale a bit to find
                            %the best color representation
                            s_cale=0.5;
                            b_norm=(abs(surf_temp(:,:,p_iter))./color_amp).^s_cale;
                            % Build HSV image (Hue=phase, Saturation=1, Value=amplitude)
                            HSV = cat(3, hue, ones(size(hue)), b_norm);
                            RGB = hsv2rgb(HSV);

                            plot_x=kx./(pi/a);
                            plot_y=ky./(pi/a);
                           figure(h1)
                            subplot(1,length(f_location),p_iter,'Parent',h1)
                            imagesc(plot_y,plot_x,flipud(RGB));   
                            axis on; axis xy; 
                            xlabel('y'); 
                            ylabel('x');
                            title([ 'harmonic' num2str(order_select(p_iter))])
                            colormap(hsv);                        
                            c = colorbar;
                            c.Ticks = [0, 0.25, 0.5, 0.75, 1];    
                            c.TickLabels = {'-π', '-π/2', '0', 'π/2', 'π'};
                            c.Label.String = 'Phase (radians)';

                            figure(h2)
                            subplot(1,length(f_location),p_iter,'Parent',h2)  
                            imagesc(plot_x,plot_y,transpose(abs(surf_temp(:,:,p_iter))))
                             xlabel('kx/(pi/a)')
                             ylabel('ky/(pi/a)')
                             set(gca,'ColorScale','log')
                             set(gca,'YDir','normal')
                             colormap(jet)
                             title(['harmonic' num2str(order_select(p_iter))])  
                    end

                      
                      
         
        end