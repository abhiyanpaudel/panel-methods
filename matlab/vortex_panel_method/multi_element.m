function sol = multi_element(contours, alpha_deg, reference)
% Clockwise contours, each starting and ending at its own trailing edge.
if nargin < 3, reference = 1; end
if nargin < 2, alpha_deg = 0; end
assert(isscalar(reference) && isfinite(reference) && reference > 0);
assert(isscalar(alpha_deg) && isfinite(alpha_deg));
m = numel(contours);
assert(m > 0);
count = zeros(m,1);
for b = 1:m
    xy = contours{b};
    assert(size(xy,2)==2 && size(xy,1)>=4 && all(isfinite(xy(:))));
    assert(isequal(xy(1,:),xy(end,:)), 'Close each contour at the trailing edge');
    x = xy(:,1); y = xy(:,2);
    assert(all(hypot(diff(x),diff(y))>0), 'Zero-length panel');
    assert(x(1:end-1)'*y(2:end) < y(1:end-1)'*x(2:end), 'Order the nodes clockwise');
    count(b) = size(xy,1)-1;
end

alpha = alpha_deg*pi/180;
n = sum(count);
last = cumsum(count+1);
first = last-count;
k = (1:n+m)';
k(last) = [];
xy = vertcat(contours{:});
dx = xy(k+1,1)-xy(k,1);
dy = xy(k+1,2)-xy(k,2);
xmid = xy(k,1)+dx/2;
ymid = xy(k,2)+dy/2;
Sj = hypot(dx,dy);
phi = atan2(dy,dx);
rhs = [sin(phi-alpha); zeros(m,1)];

an = zeros(n+m);
at = zeros(n,n+m);
cn1 = zeros(n); cn2 = zeros(n);
ct1 = zeros(n); ct2 = zeros(n);
for j = 1:n
    x = xmid-xy(k(j),1);
    y = ymid-xy(k(j),2);
    A = -x*cos(phi(j))-y*sin(phi(j));
    B = x.^2+y.^2;
    C = sin(phi-phi(j));
    D = cos(phi-phi(j));
    E = x*sin(phi(j))-y*cos(phi(j));
    F = log(1+(Sj(j)^2+2*A*Sj(j))./B);
    G = atan2(E*Sj(j),B+A*Sj(j));
    P = x.*sin(phi-2*phi(j))+y.*cos(phi-2*phi(j));
    Q = x.*cos(phi-2*phi(j))-y.*sin(phi-2*phi(j));

    cn2(:,j) = D+(0.5*Q.*F-(A.*C+D.*E).*G)/Sj(j);
    cn1(:,j) = 0.5*D.*F+C.*G-cn2(:,j);
    ct2(:,j) = C+(0.5*P.*F+(A.*D-C.*E).*G)/Sj(j);
    ct1(:,j) = 0.5*C.*F-D.*G-ct2(:,j);
    cn1(j,j) = -1; cn2(j,j) = 1;
    ct1(j,j) = pi/2; ct2(j,j) = pi/2;
end

an(1:n,k) = cn1;
an(1:n,k+1) = an(1:n,k+1)+cn2;
at(:,k) = ct1;
at(:,k+1) = at(:,k+1)+ct2;
for b = 1:m
    an(n+b,[first(b),last(b)]) = 1;
end

g = an\rhs;
vt = cos(phi-alpha)+at*g;
cp = 1-vt.^2;
dl = -cp.*(dx*cos(alpha)+dy*sin(alpha))/reference;
edge = [0; cumsum(count)];
cl = zeros(m,1);
for b = 1:m
    cl(b) = sum(dl(edge(b)+1:edge(b+1)));
end

sol.cl = sum(cl);
sol.cl_elements = cl;
sol.cp = cp;
sol.vt = vt;
sol.midpoints = [xmid,ymid];
sol.strengths = g;
sol.matrix = an;
sol.rhs = rhs;
sol.starts = k;
sol.normal = cn1.*g(k)' + cn2.*g(k+1)';
sol.tangent = ct1.*g(k)' + ct2.*g(k+1)';
end
