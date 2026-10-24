# Dark presentation build

1. Generate the chart assets:

   ```sh
   python ../analysis/steering/make_dark_chart_assets.py
   ```

2. Install the PowerPoint dependency and build:

   ```sh
   npm install
   node build_dark_deck.js
   ```

The builder writes `Harju_8min_Dark_Okabe_Ito.pptx`, `speaker_notes_dark.md` and `slide_manifest_dark.json`. It uses 9 main slides totaling 480 seconds plus 6 backups. When `title_replication_fork.jpg` is present, it is used on the title slide; otherwise the builder uses a dark native-shape fallback.

The checked Drive release contains the rendered PDF and a native Google Slides conversion. Generated chart assets are intentionally rebuilt from committed result tables rather than stored twice in Git.
