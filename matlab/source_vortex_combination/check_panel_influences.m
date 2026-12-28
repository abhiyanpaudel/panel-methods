% Run source_vortex_combination with NACA 2212, chord 1, angle 3 degrees,
% then run check_panel_influences in the same workspace.
assert(exist('cp','var') && strcmp(nacaseries,'2212') && n == 200 && c == 1 && a == 3, ...
    'Run source_vortex_combination first with inputs 2212, 1, 3.');

% The control point lies to the left of panel j for the first pair and
% to the right for the second. Integrate grad(log r) directly along j.
pairs = [74 73; 61 62];
for k = 1:size(pairs,1)
    i = pairs(k,1);
    j = pairs(k,2);
    rx = @(s) xmid(i) - xa(j) - s*cos(phi(j));
    ry = @(s) ymid(i) - ya(j) - s*sin(phi(j));
    r2 = @(s) rx(s).^2 + ry(s).^2;
    tangent = @(s) (rx(s)*cos(phi(i)) + ry(s)*sin(phi(i)))./r2(s);
    normal = @(s) (-rx(s)*sin(phi(i)) + ry(s)*cos(phi(i)))./r2(s);
    assert(abs(J(i,j) - integral(tangent,0,Sj(j))) < 1e-9, ...
        'Tangential influence mismatch at (%d,%d).', i, j);
    assert(abs(I(i,j) - integral(normal,0,Sj(j))) < 1e-9, ...
        'Normal influence mismatch at (%d,%d).', i, j);
end

% Project the pressure force onto the lift direction for clockwise nodes.
Cl = -sum(cp .* (diff(xa)*cos(alpha) + diff(ya)*sin(alpha))) / c;
assert(abs(Cl - 0.58626975) < 1e-7, 'Unexpected lift coefficient.');
fprintf('Panel influence checks passed. Cl = %.8f\n', Cl);
