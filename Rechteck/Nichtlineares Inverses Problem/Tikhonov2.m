% Inverses Problem lösen auf dem Rechteck mittels Tikhonov-Funktional
% Dazu wird der Vorwärtslöser als Operator geschrieben und das Funktional minimiert
% Als Gravitationsdaten sollen nur die Daten aus dem Satellitengürtel verwendet werden
% Hier das nichtlineare Problem
% ---------------------------------------------------------------------------------------------------------------------

clear

% Setting
addpath('../Settings');
addpath('../Lineares Inverses Problem')
load_settings_rechteck;
[A,E] = A_assembly(N);
A = randbedingungen(A,randknoten);

% Weitere Vorbereitungen
satelliten = n^2-2*n+1:n^2;                                                     % Festlegen des Satellitengürtels (obere 2 Reihen)
V_echt = zeros(n^2,1);                                                          % echte Gravitationsdaten
V_echt_sat = zeros(size(satelliten,2),1);                                       % nur die Daten im Satellitengürtel
V_gemessen = zeros(size(satelliten,2),1);                                       % Gravitationsdaten mit Messungenauigkeit
B = zeros(n^2,N^2);                                                             % für f = B * roh
F = zeros(n^2,N^2);                                                             % F Matrix des Vorwärtsoperators, F:= A(^-1)B
b = pi*G*hx*hy * ones(4,1);                                                     % lokaler Beitrag für rechte Seite
f_rand = zeros(n^2,1);                                                          % rechte Seite, die sich aus Randterm ergibt
g(randknoten(:,3)) = dirichlet;                                                 % im Inneren 0, am Rand gleich Randwerte
ungenauigkeit = 0.03;                                                           % Gibt an, wie stark das Rauschen ist
% ---------------------------------------------------------------------------------------------------------------------

% Aufbauen der Matrix B und des Teils aus Randterm
[B,f_rand] = Vorwaertsoperator(N,b,g,E);

% Zusammensetzen des Vorwaertsoperators und damit Berechnung von V
[F,V_dichte,V_rand] = V_assembly(A,B,f_rand,randknoten,g,rho);
V_echt = V_dichte + V_rand;

% Extraktion der Daten aus dem Satellitengürtel
V_echt_sat = V_echt(satelliten);

% Rauschen auf V_hom addieren für Messfehler
[V_gemessen,delta] = add_rauschen(V_echt_sat,ungenauigkeit);
% ---------------------------------------------------------------------------------------------------------------------

% Jetzt wird ausgehend vom Vorwärtslöser das inverse Problem mittels Tikhonov behandelt
F_sat = F(satelliten,:);
parameter = parameter_Regularisierung2(3,1,2,3,0,.1);
rho_const = rho_max;
rho_approx = Regularisierung2(N,hx,hy,F_sat,V_gemessen-V_rand(satelliten),parameter,M_echt,rho_const);

% Plotten
plotDichte(Ix,Iy,rho_approx)
