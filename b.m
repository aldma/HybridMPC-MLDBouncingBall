function output=b(A_g,x,m2,M1,M2,h,sigma,M3,xmax,xmin,m1)

b_0=[zeros(6,1)
    x
    0
    -x
    0
    dot(h, x)
    -dot(h, x)
    zeros(4,1)];
b00=[zeros(6,1)
    -m1
    -m2
    M1
    M2
    sigma
    M3
    zeros(4,1)];
b0=b00+b_0;

%% for one step before
x=A_g*x;
b_1=[zeros(6,1)
    x
    0
    -x
    0
    dot(h, x)
    -dot(h, x)
    -x+xmax
    x-xmin];
b1=b00+b_1;

%% for two steps before
x=A_g*x;
b_2=[zeros(6,1)
    x
    0
    -x
    0
    dot(h, x)
    -dot(h, x)
    -x+xmax
    x-xmin];
b2=b00+b_2;

%% for three steps before
x=A_g*x;
b_3=[zeros(6,1)
    x
    0
    -x
    0
    dot(h, x)
    -dot(h, x)
    -x+xmax
    x-xmin];
b3=b00+b_3;

output=[b0
    b1
    b2
    b3];
end