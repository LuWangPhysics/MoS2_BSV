function R=data_filter(R,MF)
N_remove=fix(length(R.j_no_k)/2-2.5*MF.tau/MF.dt);
t_arr=MF.t(MF.t_range);
Nt=length(t_arr);
filter_decay=MF.tau;
%remove the x direction squeeze base
for n_iter=1:6
R.J_xy_no_t_s(n_iter,end-(N_remove-1):end)=R.J_xy_no_t_s(n_iter,end-(N_remove-1):end).*exp(-((t_arr(Nt-(N_remove-1):end)-t_arr(Nt-(N_remove-1))).^2./(filter_decay^2)));
R.J_xy_no_t_s(n_iter,1:N_remove)=R.J_xy_no_t_s(n_iter,1:N_remove).*exp(-((t_arr(1:N_remove)-t_arr(N_remove)).^2./(filter_decay^2)));
end
end