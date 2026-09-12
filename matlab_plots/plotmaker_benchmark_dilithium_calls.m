% plotmaker_benchmark_dilithium_calls.m
%
% gesamtkosten (inkl setup) pro methode und dilithium szenario als
% balkendiagramm. quelle ist die overview csv, gefiltert auf n=256.
% wichtig: setup wird nur einmal pro methode bezahlt, nicht pro aufruf
% und nicht mit reps skaliert (auch bei der erwarteten signatur nicht)

%Für schöne Schrift im Latex-pdf am ende
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', 11);

clear; clc; close all;

n_dilithium = 256;

% pfad anpassen falls die csv woanders liegt
datei = '/MATLAB Drive/BA_Server_Kommunikation/benchmark_overview_all_server_2808.csv';

T = readtable(datei, 'TreatAsMissing', 'NA');
T = T(T.n == n_dilithium, :);   % aus dem sweep nur die zeile bei n=256 pro methode

% dilithium parameter (tabelle 4.1) - sicherheitsstufe hier wählen
k = 6; l = 5; reps = 5.1;     % Dilithium3
% k = 4; l = 4; reps = 4.25;  % Dilithium2
% k = 8; l = 7; reps = 3.85;  % Dilithium5

% aufrufzahlen pro szenario, direkt aus den dilithium formeln
ptw_keygen  = k*l;
ntt_keygen  = 2*ptw_keygen;
add_keygen  = k*(l-1) + k;
intt_keygen = k;

ptw_sign  = l*(k+1);
ntt_sign  = 2*ptw_sign;
add_sign  = k*(l-1) + l;
intt_sign = k + l;

ptw_verify  = k*(l+1);
ntt_verify  = 2*ptw_verify;
add_verify  = k*(l-1) + k;
intt_verify = k;

szenarien = { ...
    struct('name', 'KeyGen',                          'ntt', ntt_keygen,    'ptw', ptw_keygen,    'intt', intt_keygen,    'add', add_keygen), ...
    struct('name', 'Signaturversuch (1x)',             'ntt', ntt_sign,      'ptw', ptw_sign,      'intt', intt_sign,      'add', add_sign), ...
    struct('name', 'Signatur (erwartet, alle Vers.)',  'ntt', ntt_sign*reps, 'ptw', ptw_sign*reps, 'intt', intt_sign*reps, 'add', add_sign*reps), ...
    struct('name', 'Verifikation',                     'ntt', ntt_verify,    'ptw', ptw_verify,    'intt', intt_verify,    'add', add_verify) ...
};

% alle 9 methoden, zeile löschen = fliegt überall raus
methoden = { ...
    struct('spalte', 'naive',                                        'label', 'naiv'), ...
    struct('spalte', 'montgomery',                                    'label', 'montgomery'), ...
    struct('spalte', 'butterfly_naive',                               'label', 'butterfly (naiv)'), ...
    struct('spalte', 'butterfly_naive_pretwiddle',                    'label', 'butterfly (naiv) + pretwiddle'), ...
    struct('spalte', 'butterfly_montgomery',                          'label', 'butterfly + montgomery'), ...
    struct('spalte', 'butterfly_montgomery_pretwiddle',                'label', 'butterfly + montgomery + pretwiddle'), ...
    struct('spalte', 'butterfly_montgomery_inplace',                   'label', 'butterfly + montgomery (inplace)'), ...
    struct('spalte', 'butterfly_montgomery_inplace_pretwiddle',        'label', 'butterfly + montgomery (inplace) + pretwiddle'), ...
    struct('spalte', 'butterfly_montgomery_inplace_pretwiddle_BONO',   'label', 'butterfly + montgomery (inplace) + pretwiddle + BO/NO') ...
};
% uses_montgomery und pretwiddle-setup werden nicht hartkodiert sondern
% pro zeile direkt aus der csv gelesen (uses_montgomery spalte bzw
% NaN-check auf ntt_setup), bleibt so konsistent zu den messdaten

n_methoden = numel(methoden);
n_szenarien = numel(szenarien);

totals_us             = zeros(n_methoden, n_szenarien);  % hauptergebnis, MIT setup
totals_ohne_setup_us  = zeros(n_methoden, n_szenarien);  % nur zum gegenchecken
setup_total_us        = zeros(n_methoden, 1);            % setup summe je methode, einmalig

for m = 1:n_methoden
    zeile = T(strcmp(T.method, methoden{m}.spalte), :);
    if isempty(zeile)
        error('Methode "%s" bei n=%d nicht in der CSV gefunden.', methoden{m}.spalte, n_dilithium);
    end

    % die vier warmen kostenwerte pro aufruf, schon ohne setup
    ntt_ns  = zeile.ntt_median_ns_per_call;
    intt_ns = zeile.intt_median_ns_per_call;
    ptw_ns  = zeile.ptw_median_ns_per_call;
    add_ns  = zeile.add_median_ns_per_call;

    uses_montgomery = zeile.uses_montgomery == 1;

    % basis-setup (psi, psi^-1, n^-1) gilt für ALLE methoden, immer dabei
    setup_ns = zeile.psi_setup_median_ns + zeile.psi_inverse_setup_median_ns + zeile.n_inverse_setup_median_ns;

    % nur montgomery methoden zahlen zusätzlich n', r^2, psi_bar usw
    if uses_montgomery
        setup_ns = setup_ns + zeile.montgomery_common_setup_median_ns + zeile.psi_bar_setup_median_ns ...
                             + zeile.psi_inverse_bar_setup_median_ns + zeile.n_inverse_bar_setup_median_ns;
    end

    % nur pretwiddle methoden zahlen zusätzlich die twiddle tabelle (sonst steht NaN drin)
    has_pretwiddle_setup = ~isnan(zeile.ntt_setup_median_ns);
    if has_pretwiddle_setup
        setup_ns = setup_ns + zeile.ntt_setup_median_ns + zeile.intt_setup_median_ns;
    end

    setup_total_us(m) = setup_ns / 1e3;

    for s = 1:n_szenarien
        sz = szenarien{s};
        % reine aufrufkosten, aufrufzahl mal warme kosten pro aufruf, aufsummiert
        gesamt_ohne_setup_ns = sz.ntt * ntt_ns + sz.ptw * ptw_ns + sz.intt * intt_ns + sz.add * add_ns;

        % setup kommt nur EINMAL obendrauf, egal wie oft reps ist
        gesamt_mit_setup_ns = gesamt_ohne_setup_ns + setup_ns;

        totals_ohne_setup_us(m, s) = gesamt_ohne_setup_ns / 1e3;
        totals_us(m, s)            = gesamt_mit_setup_ns / 1e3;
    end
end

figure('Name', 'fig_dilithium_gesamt_barchart');

% ein balken pro methode, 4 gruppen (=szenarien) nebeneinander
b = bar(totals_us);
for s = 1:n_szenarien
    b(s).DisplayName = szenarien{s}.name;
end

set(gca, 'YScale', 'log');

% basewert nötig, sonst gehen log-balken nicht sauber bei 0 los
basiswert = min(totals_us(:)) * 0.1;
for s = 1:n_szenarien
    b(s).BaseValue = basiswert;
end

ylim([basiswert, max(totals_us(:)) * 2]);

set(gca, 'XTick', 1:n_methoden, ...
         'XTickLabel', cellfun(@(m) m.label, methoden, 'UniformOutput', false), ...
         'XTickLabelRotation', 30);

xlabel('Methode');
ylabel('Gesamtkosten [$\mu$s], log-Skala');
legend('Location', 'best');
grid on;

% ergebnis nochmal als tabelle in konsole, mit setup
disp('Gesamtkosten [us] je Methode (Zeile) und Szenario (Spalte), INKLUSIVE Setup (Hauptergebnis):');
ergebnis_tabelle = array2table(totals_us, ...
    'RowNames', cellfun(@(m) m.label, methoden, 'UniformOutput', false), ...
    'VariableNames', cellfun(@(s) matlab.lang.makeValidName(s.name), szenarien, 'UniformOutput', false));
disp(ergebnis_tabelle);

% zum gegenchecken die gleiche tabelle nochmal ohne setup
disp('Zur Kontrolle - Gesamtkosten [us] OHNE Setup:');
ergebnis_tabelle_ohne = array2table(totals_ohne_setup_us, ...
    'RowNames', cellfun(@(m) m.label, methoden, 'UniformOutput', false), ...
    'VariableNames', cellfun(@(s) matlab.lang.makeValidName(s.name), szenarien, 'UniformOutput', false));
disp(ergebnis_tabelle_ohne);

% und noch der setup-anteil an der erwarteten signatur, in prozent
disp('Einmalige Setup-Kosten [us] je Methode (oben in jeder szenario-spalte schon mit drin):');
setup_anteil_erwsig_pct = 100 * setup_total_us ./ totals_ohne_setup_us(:, 3);
setup_tabelle = table(setup_total_us, setup_anteil_erwsig_pct, ...
    'RowNames', cellfun(@(m) m.label, methoden, 'UniformOutput', false), ...
    'VariableNames', {'Setup_Gesamt_us', 'Anteil_an_ErwarteterSignatur_Prozent'});
disp(setup_tabelle);