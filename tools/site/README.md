# The physics0 site

`docs/` is a static page with no build step. Open `docs/index.html` directly, or serve the folder.
Every file it loads is addressed relative to the page, so it works under `/physics0/`.

## Publishing

In the repository settings, under **Pages**, choose:

| Setting | Value |
| --- | --- |
| Source | Deploy from a branch |
| Branch | `main` |
| Folder | `/docs` |
| Custom domain | leave empty |

The address is then `https://foundation-0.github.io/physics0/`. `docs/.nojekyll` makes Pages serve the
files as they are. The canonical link and the share-card tags in `docs/index.html` use that full address,
because link previews need one. Change them if the address changes.

## Checking

```bash
node tools/site/check.cjs ../point-charges
```

This compares the formulas in `docs/js/models.js` and the charge data with the published certificates,
and checks links, anchors, index coverage and share-card tags. The argument is an optional checkout of
[point-charges](https://github.com/Foundation-0/point-charges). Node is the only requirement.

```bash
node tools/site/browser.cjs
```

This serves `docs/` under `/physics0/` and operates every control at five screen sizes, with mouse, touch
and keyboard. It fails on any console message, failed request or outside request. It needs Playwright with
Chromium. Add a folder name to save screenshots, or set `VERBOSE=1` to list each check.

Both scripts test the page. They do not verify the research, which has its own verifiers.

## Rebuilding

`python3 tools/site/build_data.py ../point-charges` writes `docs/js/data.js` from certificates.
`node tools/site/images.cjs` draws the share card and the touch icon from `card.html` and `icon.svg`.
The numbers in `models.js` and the text of `index.html` are edited by hand.

When a study is added, give it an entry in the index. `check.cjs` lists any that are missing.
