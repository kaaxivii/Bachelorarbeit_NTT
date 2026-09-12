% plotmaker_benchmark_mod_arith.m
%
% liest benchmark_mod_arith csv ein und macht 2 plots (naiv vs montgomery mit setup vs montgomery direkt)

%Für schöne Schrift im Latex-pdf am ende
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', 11);

clear; clc; close all;

dateien = { ...
    struct('datei', '/MATLAB Drive/BA_Server_Kommunikation/benchmark_mod_arith_server_2808.csv', 'label', 'Testlauf') ...
};

% ab hier wird gezoomt (für den linearen plot)
K_zoom_grenze = 150;

% reihenfolge + namen wie im fließtext. zeile löschen = methode fliegt überall raus
methoden = { ...
    struct('spalte', 'naive',             'label', 'naives Multipl.', 'marker', 'o'), ...
    struct('spalte', 'montgomery_setup',  'label', 'mit Setup',        'marker', '^'), ...
    struct('spalte', 'montgomery_direct', 'label', 'direkt',           'marker', 'd') ...
};
farben = lines(numel(methoden)); % farbe pro methode, nicht pro datei, damit's konsistent bleibt

% linienstil pro datei, falls man mal mehrere vergleichen will
linienstile = {'-', '--', ':', '-.'};


% einlesen, spalte N wird zu K umbenannt (so wie in der notation von der arbeit)
alle_daten = cell(numel(dateien), 1);
for i = 1:numel(dateien)
    T = readtable(dateien{i}.datei);
    T = renamevars(T, 'N', 'K');
    alle_daten{i} = T;
end

% --- linearer plot, nur kleine K (break-even sieht man da am besten) ---
figure('Name', 'fig_modarith_linear');
hold on;
legenden_eintraege = {};

for i = 1:numel(dateien)
    T = alle_daten{i};
    maske = T.K <= K_zoom_grenze;
    stil = linienstile{mod(i - 1, numel(linienstile)) + 1};

    for m = 1:numel(methoden)
        spalte = methoden{m}.spalte;
        % baut sich den spaltennamen dynamisch zusammen und liest die spalte aus
        median_werte = T.([spalte '_median_ns'])(maske);
        plot(T.K(maske), median_werte, ...
            [stil methoden{m}.marker], 'Color', farben(m, :), ...
            'LineWidth', 1.5, 'MarkerSize', 4);
        if numel(dateien) > 1
            legenden_eintraege{end + 1} = sprintf('%s (%s)', methoden{m}.label, dateien{i}.label); %#ok<SAGROW>
        else
            legenden_eintraege{end + 1} = methoden{m}.label; %#ok<SAGROW>
        end
    end
end

% kein titel hier, steht schon in der latex caption
xlabel('Kettenl\"{a}nge $K$', 'Interpreter', 'latex');
ylabel('Zeit pro Kette [ns]');
legend(legenden_eintraege, 'Location', 'best');
grid on;
hold off;


% --- log-log plot, diesmal der ganze K bereich ---
figure('Name', 'fig_modarith_loglog');
hold on;
legenden_eintraege2 = {};

for i = 1:numel(dateien)
    T = alle_daten{i};
    stil = linienstile{mod(i - 1, numel(linienstile)) + 1};

    for m = 1:numel(methoden)
        spalte = methoden{m}.spalte;
        median_werte = T.([spalte '_median_ns']);

        loglog(T.K, median_werte, [stil methoden{m}.marker], ...
            'Color', farben(m, :), 'LineWidth', 1.5, 'MarkerSize', 4);
        if numel(dateien) > 1
            legenden_eintraege2{end + 1} = sprintf('%s (%s)', methoden{m}.label, dateien{i}.label); %#ok<SAGROW>
        else
            legenden_eintraege2{end + 1} = methoden{m}.label; %#ok<SAGROW>
        end
    end
end

xlabel('Kettenl\"{a}nge $K$, log-Skala', 'Interpreter', 'latex');
ylabel('Zeit pro Kette [ns], log-Skala');
lgd2 = legend(legenden_eintraege2, 'Location', 'best');
lgd2.BackgroundAlpha = 0.7;
grid on;
set(gca, 'XScale', 'log', 'YScale', 'log');
hold off;