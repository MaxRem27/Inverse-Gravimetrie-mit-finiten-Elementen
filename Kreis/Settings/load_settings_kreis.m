% Allgemeine Vorbereitungen für das inverse Gravimetrieproblem
% Dieses Skript legt das Setting des Problems auf dem Kreis fest
% aktive_zellen beinhaltet alle Zellen, die im Kreis liegen. Jede Zelle wird mit i,j und der
% globalen Zellennummer angelegt. Verwendbar als Zuordnung für die Indices von rho,A,f,V,..
% aktive_knoten analog für alle Knoten
% -------------------------------------------------------------------------------------------------

% Gitter und Zellen
R = 1;                                                                          % Radius Rechengebiet
N = 20;                                                                         % Anzahl Zellen pro Richtung
n = N + 1;                                                                      % Anzahl Eckpunkte
h = 2*R/N;                                                                      % Schrittweite
[aktive_zellen,n_zellen] = find_zellen(R,N,h);                                  % Zellen im Kreis
[aktive_knoten,n_knoten,randknoten,n_randknoten] = ...
find_knoten(aktive_zellen,n_zellen,n);                                          % Knoten im Kreis und Randknoten

% Allokation aller Matrizen und Vektoren
A = sparse(n_knoten,n_knoten);                                                  % Systemmatrix (dünn besetzt)
rho = zeros(n_zellen,1);                                                        % Dichte (konstant pro Zelle)
f = zeros(n_knoten,1);                                                          % Lastvektor
V = zeros(n_knoten,1);                                                          % Gravitationspotential (gesucht pro Ecke)
g = zeros(n_knoten,1);                                                          % Werte der Hilfsfunktion g (Homogenisierung)
dirichlet = zeros(n_randknoten,1);                                              % Randbedingungen für Randknoten
vergleichsloesung_V = zeros(n_knoten,1);                                        % Mittels Gaußquadratur berechnetes Gravitationspotential

% Sonstiges
G = 6.67e-11;                                                                   % Gravitationskonstante
phi = linspace(0,2*pi,50); r = .5+.3*sin(3*phi);                                % Radius vom Winkel abhängig
berandung = r.*[cos(phi); sin(phi)];                                            % Berandung, jede Spalte repräsentiert einen Berandungspunkt
rho = dichte_aus_berandung(R,N,h,berandung,aktive_zellen,n_zellen);             % Dichte

% Randbedingungen über Quadratur (direkte Auswertung des Integrals für V auf dem Rand)
for i = 1:n_randknoten
  dirichlet(i) = quadratur_randwerte(R,N,h,randknoten(i,:),aktive_zellen,n_zellen,rho,G);
endfor

% Kenntnisse über wahre Dichte rho
M_echt = h^2 * sum(rho);
rho_max = max(rho);                                                             % maximal auftretende Dichte

% Zum Vergleich für die approximierten Gravitationsdaten
%vergleichsloesung_V = quadratur_vergleichsloesung(R,h,aktive_zellen,aktive_knoten,n_zellen,n_knoten,rho,G);


