% plotmaker_benchmark_dilithium_calls_amortization.m
%
% zeigt für alle 9 methoden, wie sich die einmaligen setup-kosten über
% eine wachsende anzahl S an signaturvorgängen amortisieren.
%
% setup_ns(m) = Basis + Montgomery (falls zutreffend) + methodenspezifisch,
% das ist die einmalzahlung bevor die erste signatur erzeugt wird, und wird
% hier einmal bezahlt und dann auf S signaturen verteilt:
%
%   T_gesamt(S) = Setup_einmalig + S * Kosten_pro_Signaturversuch(erwartet)

%Für schöne Schrift im Latex-pdf am ende
set(groot, 'defaultTextInterpreter', 'latex');
set(groot, 'defaultAxesTickLabelInterpreter', 'latex');
set(groot, 'defaultLegendInterpreter', 'latex');
set(groot, 'defaultAxesFontSize', 11);

clear; clc; close all;

n_dilithium = 256;  % dilithium parametergröße, fest

% pfad ggf anpassen:
datei = '/MATLAB Drive/BA_Server_Kommunikation/benchmark_overview_all_test_jannik.csv';

T = readtable(datei, 'TreatAsMissing', 'NA');
T = T(T.n == n_dilithium, :);   % aus dem n-sweep nur die zeile pro methode bei n=256 rausfiltern

% dilithium parameter (tabelle 4.1), sicherheitsstufe hier wählen:
k = 6; l = 5; reps = 5.1;     % Dilithium3
% k = 4; l = 4; reps = 4.25;  % Dilithium2
% k = 8; l = 7; reps = 3.85;  % Dilithium5

% erwartetes signatur szenario, ein versuch dann mit reps gewichtet:
ptw_sign  = l*(k+1);
ntt_sign  = 2*ptw_sign;
add_sign  = k*(l-1) + l;
intt_sign = k + l;

% mit den reps gewichtet, weil man im schnitt öfter als einmal ranmuss (rejection sampling)
sig_ntt  = ntt_sign  * reps;
sig_ptw  = ptw_sign  * reps;
sig_intt = intt_sign * reps;
sig_add  = add_sign  * reps;

% liste aller 9 methoden, spalte muss zum csv spaltennamen passen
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

n_methoden = numel(methoden);

S = round(logspace(0, 4, 200));  % x-achse, 1 bis 10000 signaturen, log verteilt

% pro methode: einmalig anfallendes setup und kosten pro signaturversuch
setup_ns   = zeros(n_methoden, 1);
percall_ns = zeros(n_methoden, 1);

% setup nochmal einzeln aufgeschlüsselt, nur für die kontrolltabelle unten
setup_basis_ns       = zeros(n_methoden, 1);
setup_montgomery_ns  = zeros(n_methoden, 1);
setup_spezifisch_ns  = zeros(n_methoden, 1);

for m = 1:n_methoden
    zeile = T(strcmp(T.method, methoden{m}.spalte), :);
    if isempty(zeile)
        error('Methode "%s" bei n=%d nicht in der CSV gefunden.', methoden{m}.spalte, n_dilithium);
    end

    % warme kosten pro einzelaufruf, direkt aus der csv
    ntt_ns  = zeile.ntt_median_ns_per_call;
    intt_ns = zeile.intt_median_ns_per_call;
    ptw_ns  = zeile.ptw_median_ns_per_call;
    add_ns  = zeile.add_median_ns_per_call;

    % nan heißt einfach, dass die methode diesen setup-schritt nicht braucht
    basis = zeile.global_basic_setup_median_ns;
    if isnan(basis), basis = 0; end

    montgomery = zeile.global_montgomery_setup_median_ns;
    if isnan(montgomery), montgomery = 0; end

    spez_ntt = zeile.ntt_setup_median_ns;
    if isnan(spez_ntt), spez_ntt = 0; end
    spez_intt = zeile.intt_setup_median_ns;
    if isnan(spez_intt), spez_intt = 0; end
    spezifisch = spez_ntt + spez_intt;

    setup_basis_ns(m)      = basis;
    setup_montgomery_ns(m) = montgomery;
    setup_spezifisch_ns(m) = spezifisch;
    setup_ns(m) = basis + montgomery + spezifisch;

    % kosten für einen kompletten signaturversuch, mit den sig_* gewichten von oben
    percall_ns(m) = sig_ntt*ntt_ns + sig_ptw*ptw_ns + sig_intt*intt_ns + sig_add*add_ns;
end

% abbildung 1: alle methoden zusammen
figure('Name', 'fig_dilithium_amort_persig');
hold on;
for m = 1:n_methoden
    avg_us = (setup_ns(m) + S * percall_ns(m)) ./ S / 1e3;
    semilogx(S, avg_us, 'DisplayName', methoden{m}.label, 'LineWidth', 1.3);
end
hold off;
set(gca, 'XScale', 'log');
xlabel('Anzahl Signaturvorg\"{a}nge $S$');
ylabel('durchschn. Zeit pro Signatur [$\mu$s]');
legend('Location', 'best');
grid on;

% wie groß ist der setup-anteil, wenn man NUR eine einzige signatur acht
setup_anteil_prozent = 100 * setup_ns ./ percall_ns;

% kontrolltabelle zum gegenchecken der zahlen
disp('Setup [us] nach Anteil, gesamt, erwartete Kosten pro Signatur [us] und Setup-Anteil an EINER Signatur [%]:');
kontroll_tabelle = table(setup_basis_ns/1e3, setup_montgomery_ns/1e3, setup_spezifisch_ns/1e3, setup_ns/1e3, ...
    percall_ns/1e3, setup_anteil_prozent, ...
    'RowNames', cellfun(@(m) m.label, methoden, 'UniformOutput', false), ...
    'VariableNames', {'Setup_Basis_us', 'Setup_Montgomery_us', 'Setup_Methodenspezifisch_us', ...
                       'Setup_Gesamt_us', 'ProSignatur_us_erwartet', 'SetupAnteil_an_1_Signatur_Prozent'});
disp(kontroll_tabelle);

% nur die butterfly varianten rausfiltern, damit man die auch mal im plot sieht
ist_butterfly = cellfun(@(m) startsWith(m.spalte, 'butterfly'), methoden);
idx_butterfly = find(ist_butterfly(:))';

% abbildung 2: nur butterfly methoden, quasi zoom aufs interessante
figure('Name', 'fig_dilithium_amort_butterfly');
hold on;
for m = idx_butterfly
    avg_us = (setup_ns(m) + S * percall_ns(m)) ./ S / 1e3;
    semilogx(S, avg_us, 'DisplayName', methoden{m}.label, 'LineWidth', 1.3);
end
hold off;
set(gca, 'XScale', 'log');
xlabel('Anzahl Signaturvorg\"{a}nge $S$');
ylabel('durchschn. Zeit pro Signatur [$\mu$s]');
legend('Location', 'best');
grid on;