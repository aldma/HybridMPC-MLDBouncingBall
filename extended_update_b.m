function b = extended_update_b(b,M1,M2,m1,m2,M3,h,sigma,xnow)
% see eq (22), paper 280.pdf
    % constant part
    b0=[zeros(6,1)          % // blocks 5-6-7-8
        sigma               % // block 9=11
        M3                  % // block 10=12
        -m1                 % // block 13
        -m2                 % // block 14
        M1                  % // block 15
        M2];                % // block 16
    % linear part in x
    Ax = zeros(14,2);
    Ax(7,:) = -h';          % // block 9=11
    Ax(8,:) = h';           % // block 10=12
    Ax(9:10,:) = -eye(2);   % // block 13
    Ax(12:13,:) = eye(2);   % // block 15
    % update
    b(1:14) = b0 - Ax*xnow;
end