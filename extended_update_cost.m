function S2 = extended_update_cost(S2,Q_c,R_c,Q_d,R_d,P,xnow,idxa,Adyn,A_g)
[~,S2orig] = costfunction(Adyn,Q_c,A_g,Q_d,R_d,R_c,P,xnow);
S2(idxa) = S2orig;
end