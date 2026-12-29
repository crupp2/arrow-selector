# arrow-selector

An offline-ready GitHub Pages calculator for vibration and ballistic calculations of archery arrows. It is useful for sizing of arrows for recurve bows. The intent is to accomodate the so-called "archer's paradox" so that matched arrows cleanly clear the plunger.

The page provides:

- Arrow geometry, endpoint masses, center-of-gravity, and static-spine inputs.
- First- and second-mode vibration frequencies, node locations, and normalized mode-shape plots.
- Arrow exit velocity, primary transit time, plunger-node transit time, and cycle-frequency calculations.
- Matched-spine targets for cycle timing.
- Shareable URLs that preserve the current setup.
- A local run comparison log with CSV export for individual results and multiple logged runs.

Numerical calculations are implemented in `calculations.js`, separate from page rendering.
Run the calculation regression tests with `node --test` (Node.js 18 or newer).

Calculations assume:
- Vibration of a free-free beam with masses located at positions relative to both ends.
- Automated unit handling and conversions.
- Arrow spine calculations derived from standard testing protocols.
- An arrow will start its cycle upon release, will vibrate at its fundamental frequency, and will accelerate forward simultaneously. Matching the passing of the rear node of the first mode shape with the phase of the arrow vibration is the primary goal.
