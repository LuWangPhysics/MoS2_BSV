function [f,Ef]=FT_t_to_f(t,Et)

                     dt=t(2)-t(1);
                     f=linspace(-1/(2*dt),1/(2*dt),length(t));
                     df=1/dt/length(t);
                     Ef=fftshift(fft(ifftshift(Et)))./(length(t)*df);

end 