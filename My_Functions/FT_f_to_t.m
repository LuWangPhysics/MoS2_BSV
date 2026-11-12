function [t,Et]=FT_f_to_t(f,Ef)
                     df=f(2)-f(1);
                     dt=1/df/length(f);
                     t=linspace(-1/(2*df),1/(2*df),length(f));
                    
                     
                     Et=fftshift(ifft(ifftshift(Ef)))/dt; 
                  

end 