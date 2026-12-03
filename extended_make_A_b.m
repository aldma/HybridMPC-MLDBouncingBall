function [A, b] = extended_make_A_b(N,M1,M2,m1,m2,M3,m3,h,sigma,xnow)
% see eq (22), paper 280.pdf
    if nargin < 10
        xnow = [];
    end
    if isempty(xnow)
        xnow = zeros(2,1);
    end
    noptx = 7*N;
    A = zeros(14*N,noptx);
    b = zeros(14*N,1);
    % constant part
    A0=[1 0 0 -M1(1) 0      % z1 <= M1*rho // block 5
        0 1 0 -M1(2) 0
        0 0 1 -M2 0         % z2 <= M2*rho // block 6
        -1 0 0 m1(1) 0      % z1 >= m1*rho // block 7
        0 -1 0 m1(2) 0
        0 0 -1 m2 0         % z2 >= m2*rho // block 8
        0 0 0 (m3+sigma) 0  % // block 9=11
        0 0 0 (M3-sigma) 0  % // block 10=12
        1 0 0 -m1(1) 0      % z1 - x + m1*(1-rho) <= 0 // block 13
        0 1 0 -m1(2) 0
        0 0 1 -m2 -1        % z2 - u + m2*(1-rho) <= 0 // block 14
        -1 0 0 M1(1) 0      % x - z1 - M1*(1-rho) <= 0 // block 15
        0 -1 0 M1(2) 0
        0 0 -1 M2 1];       % u - z2 - M2*(1-rho) <= 0 // block 16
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
    % build up
    for j = 1:N
        irow = (1:14)+14*(j-1);
        if j == 1
            A(irow,1:5) = A0;
            A(irow,6:7) = 0;
            b(irow) = b0 - Ax*xnow;
        else
            A(irow,(1:5)+7*(j-1)) = A0;
            A(irow,(6:7)+7*(j-2)) = Ax;
            b(irow) = b0;
        end
    end
end