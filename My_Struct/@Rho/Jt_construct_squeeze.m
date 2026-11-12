function obj=Jt_construct_squeeze(obj,C,MF)   

%test=zeros(length(MF.t_start:MF.t_end),length(MF.t_start:MF.t_end));
            if length(MF.t)<MF.type_N
                              
                                 % -------------------------------------------------------

                                  for iter_tau=MF.t_start+1:MF.t_end

                                   %---------------------------------------------
                                    %for squeezing
                                    %---------------------------------------------
                                    %t>t2_arr
                                     t2_arr=MF.t(MF.t_start:(iter_tau-1));
                                     temp=obj.numerical_squeeze(C,MF,MF.t(iter_tau),t2_arr);

                                     obj.J_exp_squeeze(1:length(temp),iter_tau-MF.t_start+1)=temp;



                                  end
            else
                         %for fine dt data points, to save memory, it goes back to
                         %brute force integration
                                  obj.magic_operation_squeeze=@(C,f1_HI,MF) obj.manipulate_long_squeeze(C,f1_HI,MF);
            end


end