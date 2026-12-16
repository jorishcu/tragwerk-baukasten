# Tragwerk-Baukasten

Ebene Tragwerke im Browser zusammenbauen und berechnen, wie auf Rasterpapier.

**Bausteine**
- Stäbe: Biegestab, Pendelstab, Gelenk
- Lager: Festlager, Loslager, Einspannung, Parallelführung (in jedem Winkel drehbar)
- Lasten: Einzellast, Einzelmoment, Streckenlast, Dreieckslast, Trapezlast (auch nur über einen Teil des Stabs)

**Berechnung**
- Statische Bestimmtheit mit dem Abzählkriterium `n = a + 3·s − 3·k − r`, verschiebliche Systeme werden erkannt
- Auflagerkräfte mit Gleichgewichtsprobe (ΣH, ΣV, ΣM)
- Schnittgrößen N, Q, M als Zustandslinien, mit Werten an den Stabenden und am Momentenmaximum
- Werte an jeder Stelle: mit der Maus über einen Stab fahren

## So wird gerechnet

`solver.js` rechnet mit dem **Weggrößenverfahren** (Matrix-Steifigkeitsmethode), wie gängige Stabwerksprogramme:

1. Für jeden Stab wird die Steifigkeitsmatrix aufgestellt; Gelenke an Stabenden werden durch statische Kondensation eingebaut.
2. Strecken-, Dreiecks- und Trapezlasten werden über Gauß-Integration in gleichwertige Knotenlasten umgerechnet.
3. Das Gleichungssystem wird mit dem Gauß-Verfahren gelöst. Ist es singulär, ist das System kinematisch verschieblich.
4. Aus den Verschiebungen folgen Auflagerkräfte und Stabendkräfte; N, Q und M werden entlang des Stabs exakt aufintegriert.

Annahmen: linear-elastisch, kleine Verformungen, Biegetheorie nach Bernoulli. Bei statisch bestimmten Systemen sind die Ergebnisse unabhängig von EI. Bei statisch unbestimmten Systemen zählt das Verhältnis der Steifigkeiten; „dehnstarr“ rechnet mit EA = 100 000 · EI (Abweichung zu EA → ∞ etwa 0,001 %).

Vorzeichen: H positiv nach rechts, V positiv nach oben, Momente positiv gegen den Uhrzeigersinn. Schnittgrößen werden zur gestrichelten Faser hin gezeichnet; ein positives Moment erzeugt dort Zug.

## Dateien

| Datei | Inhalt |
|-------|--------|
| `index.html` | Oberfläche: Raster, Werkzeuge, Zeichnung, Eingaben, Ergebnisse |
| `solver.js` | Rechenkern (ohne Abhängigkeiten, läuft im Browser und in Node) |
| `test/statik.test.js` | Prüft den Rechenkern gegen Handrechnungen |

## Starten und testen

- Benutzen: `index.html` im Browser öffnen. Es wird nichts installiert.
- Tests: `node test/statik.test.js`

## Online stellen

Über **GitHub Pages**: *Settings → Pages → Branch `main`, Ordner `/ (root)` → Save*. Bei einem privaten Repo braucht GitHub Pages ein kostenpflichtiges Konto; sonst das Repo vorher öffentlich stellen.

## Bedienung

- Stäbe ziehen oder Punkt für Punkt klicken, Esc beendet die Kette.
- Lager, Gelenke und Einzellasten auf Knoten oder Stab klicken; der Stab wird dort geteilt. Ein Lager nochmal anklicken dreht es um 90°.
- Strecken- und Dreieckslasten: Klick belastet den ganzen Stab, Ziehen nur den Bereich (auch über mehrere Stäbe in einer Linie).
- Mit der Auswahl anklicken und rechts Werte ändern; Knoten lassen sich ziehen.
- Tasten: Entf löscht, R dreht ein Lager, Strg+Z/Strg+Y, Buchstaben wählen Werkzeuge.
- Das System bleibt im Browser gespeichert; „Export / Import“ sichert es als Text.
