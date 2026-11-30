# Adding the two plant species to CRISPRCut

CRISPRCut is seventeen repositories under `tdblab`: one hub and sixteen
species. Fourteen of the species are already live. This round adds two:

| Repository | Species |
| --- | --- |
| `crisprcut-arabidopsis` | *Arabidopsis thaliana* |
| `crisprcut-wolffia` | *Wolffia australiana* |

Your GitHub Pages is served on your own domain, so everything appears under
`https://tirthadasbanerjee.com/`, not `tdblab.github.io`. That domain is set on
your `tdblab.github.io` repository, not on any of these, so nothing below
touches it.

Three zips come with this round:

| Zip | Goes to |
| --- | --- |
| `crisprcut-hub.zip` | the existing `CRISPRCut` repository |
| `crisprcut-arabidopsis.zip` | a new repository |
| `crisprcut-wolffia.zip` | a new repository |

The repository names must match the table exactly, because the hub's
`species.js` points at those addresses.

Do the hub last if you would rather the cards never point at a page that is
not up yet. Doing it first is fine too: the hub says "Could not reach" next to
a species until its Pages build finishes, and sorts itself out on its own.

## Step 1: the two new species

Do these one at a time, Arabidopsis first.

1. Unzip the species zip. It unpacks to a folder already named after its
   repository, such as `crisprcut-arabidopsis`, so there is nothing to rename.
   Put it next to your other repositories, in the same folder `CRISPRCut` sits in.
2. In GitHub Desktop: **File → Add local repository**, **Choose...**, pick that
   folder.
3. Desktop will say the directory is not a Git repository and offer a link to
   **create a repository** instead. Click that link.
4. In the dialog: leave **Name** as it is, leave **Git ignore** on **None**, and
   leave **License** on **None**. Git ignore must stay None, or it will quietly
   leave files out. Click **Create repository**.
5. Type a summary such as `Guide atlas: Arabidopsis thaliana` and click
   **Commit to main**. Desktop reads tens of thousands of files here and may
   look frozen for a few minutes. Let it run.
6. Click **Publish repository** at the top. In the dialog, **untick "Keep this
   code private"**, then click **Publish repository**. The upload is a few
   hundred megabytes, so give it time.
7. On github.com, open the new repository, click **Settings**, then **Pages** in
   the left sidebar. Under Build and deployment set Source to **Deploy from a
   branch**, Branch to **main**, folder to **/ (root)**, and click **Save**.
8. Wait a minute or two, then open its address, for example
   `https://tirthadasbanerjee.com/crisprcut-arabidopsis/`.

Then repeat all eight steps for `crisprcut-wolffia`.

Arabidopsis will warn that `data/guides_top.tsv` is 53 MB. Git warns
above 50 MiB and the push still goes through; the hard limit is 100 MiB.
Zebrafish gave the same warning when you pushed it.

## Step 2: the hub

The hub is the only place the species list lives, so the fourteen sites
already up start showing the two new ones in their dropdown as soon as this is
pushed. You do not touch those fourteen repositories at all.

1. Unzip `crisprcut-hub.zip`. It gives a folder called `CRISPRCut`. Keep it
   aside for a moment; you only need what is inside it.
2. Open the `CRISPRCut` folder on your machine. Delete everything in it **except
   the hidden `.git` folder**. If you cannot see `.git`, turn on hidden items in
   File Explorer's View menu, so you can be sure you are leaving it alone. That
   folder is what connects this copy to GitHub; deleting it would make Desktop
   forget the repository.
3. Copy everything from inside the unzipped `CRISPRCut` folder into the now-empty
   `CRISPRCut` folder. You want `index.html`, `species.js`, `assets`, `pipeline`,
   `README.md`, `DEPLOY.md` and the hidden `.nojekyll` sitting directly in
   `CRISPRCut`, not a second `CRISPRCut` folder inside it.
4. In GitHub Desktop, select the `CRISPRCut` repository. It will list a handful
   of changed files, `species.js` among them.
5. Type a summary such as `Add Arabidopsis and Wolffia` and click
   **Commit to main**.
6. Click **Push origin**.

Pages is already switched on for this repository, so there is nothing to
configure.

## Step 3: check the whole thing

1. Open `https://tirthadasbanerjee.com/CRISPRCut/`. You should see 16 species
   cards, with Arabidopsis and Wolffia among them.
2. Search `LFY` there. Arabidopsis should answer, and Wolffia should answer with
   its own gene carrying the Arabidopsis name.
3. Click one. It should open that species site at that gene, showing guides.
4. On any species page, old ones included, the dropdown in the header should now
   list 16 species and "All species".

If the dropdown still shows 14, the hub has not finished building. If the hub
says "Could not reach" a species, that species' Pages build has not finished
yet. Either way, wait a minute and press Ctrl+F5.

## Adding the next species later

`species.js` in the hub repository is the only list. Add an entry, commit, push,
and both the hub and every species site pick it up. Nothing else changes.

## If something goes wrong

* **Desktop says the repository already exists**: you already added that folder.
  Pick it from the repository list at the top left instead of adding it again.
* **"Keep this code private" was left ticked**: Settings → General → Change
  visibility → make public. Pages will not serve a private repository on a free
  account.
* **Pages shows 404 after a successful push**: the branch or folder in
  Settings → Pages does not match. It should be `main` and `/ (root)`.
* **The page is one huge logo with everything stacked underneath**: you are
  looking at `index.html` on its own, without the `assets` folder beside it.
  Open the page from the unzipped folder, not from a single file you saved out
  of it.
* **The page loads but is blank or unstyled**: the hidden `.nojekyll` file is
  missing from the repository root. It is in every zip. Without it GitHub hides
  folders whose names begin with an underscore.
* **A file is rejected as over 100 MB**: nothing in these builds is that large,
  so check you have not copied a genome FASTA in by accident. The builds contain
  no genome files.
* **The hub still shows 14 species**: your browser cached it. Press Ctrl+F5 once.
