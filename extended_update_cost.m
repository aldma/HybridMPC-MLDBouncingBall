function S2 = extended_update_cost(S2,Q_c,Q_d,xnow,idxa)
% add z1' (Qc-Qd) x
idx = idxa(1:2);
S2(idx) = (Q_c-Q_d)*xnow;
end