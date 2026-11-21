% Allgemeine Vorbereitungen für das inverse Gravimetrieproblem
% Dieses Skript legt das Setting des Problems auf dem Einheitsquadrat fest
% -------------------------------------------------------------------------------------------------

% Gitter und Anzahl Zellen
Ix = 1; Iy = 1;                                                                 % Intervalllängen, gleich damit Quadrat
N = 20;                                                                         % Anzahl Zellen pro Richtung
n = N + 1;                                                                      % Anzahl Eckpunkte
hx = Ix / N; hy = Iy / N;                                                       % Schrittweite
anzahl_randknoten = 4*n-4;                                                      % Einfache Überlegung, 4*(n-1)

% Allokation aller Matrizen und Vektoren
A = sparse(n^2,n^2);                                                            % Systemmatrix (dünn besetzt)
rho = zeros(N^2,1);                                                             % Dichte (konstant pro Zelle)
f = zeros(n^2,1);                                                               % Lastvektor
V = zeros(n^2,1);                                                               % Gravitationspotential (gesucht pro Ecke)
g = zeros(n^2,1);                                                               % Werte der Hilfsfunktion g (Homogenisierung)
randknoten = zeros(anzahl_randknoten,3);                                        % globale Nummern der Randknoten
dirichlet = zeros(anzahl_randknoten,1);                                         % Randbedingungen für Randknoten
vergleichsloesung_V = zeros(n^2,1);                                             % Mittels Gaußquadratur berechnetes Gravitationspotential

% Sonstiges
G = 6.67e-11;                                                                   % Gravitationskonstante
berandung = @(x) .1*sin(3*pi*x) + .4;                                           % Berandung
rho = dichte_aus_berandung(N, hx, hy, berandung);                               % Dichte
randknoten = find_randknoten(n,anzahl_randknoten);                              % Spalte 1: i-Wert (x), Spalte 2: j-Wert (y), Spalte 3: Nummer des Knotens

% Randbedingungen über Quadratur (direkte Auswertung des Integrals für V auf dem Rand)
for i = 1:anzahl_randknoten
  dirichlet(i) = quadratur_rand(N,hx,hy,randknoten(i,:),rho,G);
endfor

% Kenntnisse über wahre Dichte rho
M_echt = hx * hy * sum(rho);
rho_max = max(rho);                                                             % maximal auftretende Dichte

% Zum Vergleich
%vergleichsloesung_V = quadratur_vergleichsloesung(N,hx,hy,rho,G);


