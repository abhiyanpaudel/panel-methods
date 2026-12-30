% Select '30p30n' or 'clark-y'.
section = '30p30n';
if strcmp(section,'30p30n')
    alpha = 21.34;
    i = 561; j = 917;
else
    alpha = 6;
    i = 220; j = 340;
end

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
folder = fullfile(root,'coordinates',section);
airfoil = {load(fullfile(folder,'slat.dat')), load(fullfile(folder,'main.dat')), ...
           load(fullfile(folder,'flap.dat'))};
sol = multi_element(airfoil,alpha);
names = {'Slat','Main','Flap'};
for b = 1:3
    fprintf('%s  %.6f\n',names{b},sol.cl_elements(b))
end
fprintf('Total Cl  %.6f\n',sol.cl)
fprintf('Panel %d at probe %d: vn/U = %.8f, vt/U = %.8f\n', ...
        j,i,sol.normal(i,j),sol.tangent(i,j))

figure
subplot(2,1,1)
hold on
for b = 1:3
    plot(airfoil{b}(:,1),airfoil{b}(:,2))
end
axis equal
xlabel('x/c'); ylabel('y/c')
legend(names,'Location','best')
subplot(2,1,2)
hold on
first = 1;
for b = 1:3
    rows = first:first+size(airfoil{b},1)-2;
    plot(sol.midpoints(rows,1),sol.cp(rows))
    first = rows(end)+1;
end
set(gca,'YDir','reverse')
xlabel('x/c'); ylabel('C_p')
