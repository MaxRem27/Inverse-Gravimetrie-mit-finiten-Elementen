% Gaußquadratur auf einem Quadrat [x0,x1]x[y0,y1] mit Seitenlänge hx=hy
% Wir legen uns auf 3 Gaußpunkte fest
% -------------------------------------------------------------------------------------------------

function I = gaussquadratur(x0,x1,y0,y1,x_coord,y_coord)

    % Vorbereitungen
    I = 0;                                                                      % Integral
    t = [-sqrt(3/5),0,sqrt(3/5)];                                               % Gaußpunkte auf [-1,1]
    w = [5/9,8/9,5/9];                                                          % Gewichte

    % Transformation auf echtes Rechteck
    x = ((x1-x0)*t + (x1+x0))/2;                                                % Gaußpunkte auf echtem Rechteck
    y = ((y1-y0)*t + (y1+y0))/2;

    % Skalierungsfaktor der Transformation
    faktor = (x1-x0)*(y1-y0)/4;                                                 % Verhältnis Fläche zur Fläche von [-1,1]

    % Tensorprodukt Gaußquadratur
    for i = 1:3
        for j = 1:3

            f = 1/sqrt((x(i)-x_coord)^2 + (y(j)-y_coord)^2);
            I += w(i)*w(j)*f;                                                   % Gaußquadratur als Tensorregel

        end
    end

    I *= faktor;

end
