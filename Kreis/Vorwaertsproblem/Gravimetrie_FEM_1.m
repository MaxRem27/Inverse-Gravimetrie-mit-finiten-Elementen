% Vorwärtslöser für das Gravitationspotential auf dem Kreis
% In ../Settings/load_settings_kreis finden sich alle Parameter zum Ändern
% Dieser Code kann sowohl für konstante Dichte und gesuchte Berandung als auch für
% gegebene Berandung und gesuchte (nichtkonstante) Dichte verwendet werden
% ---------------------------------------------------------------------------------------------------------------------

clear

% Vorbereitungen
addpath('../Settings');
load_settings_kreis;
% ---------------------------------------------------------------------------------------------------------------------
% Aufbauen der Steifigkeitsmatrix
[A,E] = A_assembly(aktive_zellen,n_zellen,aktive_knoten,n_knoten);

% Aufbauen der rechten Seite
[f,g] = f_assembly(N,G,h,aktive_knoten,n_knoten,aktive_zellen,n_zellen,rho,randknoten,dirichlet,E);

%Randbedingungen für das homogenisierte Problem
[A,f] = randbedingungen(n,A,f,randknoten,n_randknoten);
% ---------------------------------------------------------------------------------------------------------------------
% Lösen des LGS
V = A\f;
V += g;
% ---------------------------------------------------------------------------------------------------------------------
% Plot
plot_V(n,R,V,h,berandung,aktive_knoten,aktive_zellen,n_zellen);
%plot_V(n,R,vergleichsloesung_V,h,berandung,aktive_knoten,aktive_zellen,n_zellen);

