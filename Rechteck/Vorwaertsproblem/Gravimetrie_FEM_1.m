% Vorwärtslöser für das Gravitationspotential auf dem Einheitsquadrat
% In ../Settings/load_settings_rechteck finden sich alle Parameter zum Ändern
% Dieser Code kann sowohl für konstante Dichte und gesuchte Berandung als auch für
% gegebene Berandung und gesuchte (nichtkonstante) Dichte verwendet werden
% ---------------------------------------------------------------------------------------------------------------------

clear

% Vorbereitungen
addpath('../Settings');
load_settings_rechteck;
% ---------------------------------------------------------------------------------------------------------------------
% Aufbauen der Steifigkeitsmatrix
[A,E] = A_assembly(N);

% Aufbauen der rechten Seite
[f,g] = f_assembly(N,G,hx,hy,rho,randknoten,dirichlet,E);

%Randbedingungen für das homogenisierte Problem
[A,f] = randbedingungen(n,A,f,randknoten,anzahl_randknoten);
% ---------------------------------------------------------------------------------------------------------------------
% Lösen des LGS
V = A\f;
V += g;
% ---------------------------------------------------------------------------------------------------------------------
% Plot
plot_V(n,Ix,Iy,V,berandung);

% Vergleichslösung
%figure;
%plot_V(n,Ix,Iy,vergleichsloesung_V,berandung);

