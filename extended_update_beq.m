function beq = extended_update_beq(beq,A_g,C_g,xnow)
% see eq (23), paper 280.pdf
    beq(1:2) = A_g*xnow + C_g;
end