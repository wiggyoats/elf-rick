# Indie game side income for a solo part-time developer (late 2026): small commercial games and game assets/tools

Notes compiled 9 December 2026. All revenue figures for Steam are third-party modelled estimates of GROSS revenue (before Valve's 30% cut, refunds, VAT) unless stated; Valve publishes no sales data. Several sources are secondary blogs; these are flagged. "Flockbay" figures come from a Steam-catalogue market tool queried directly on 2026-12-09 (tool output, no public URL).

## 1. Steam: what small solo games earn, release volume, and which small-scope genres over-perform

### Takeaway
The median Steam release earns somewhere between a few hundred and a few thousand dollars gross lifetime depending on the estimator (roughly $250-$320 per Gamalytic for 2025 releases; ~$1,700-$2,300 per review-multiplier models), about two thirds of releases gross under $1k, and only ~3% reach 1,000 reviews (~$150k+). Release volume has exploded in 2026 (27k+ by mid-November vs ~21k in all of 2025, with roughly half of 2026 releases carrying an AI disclosure), so the base rate is getting worse; roguelike deckbuilders and cozy pixel games show about double the baseline hit rate, while idle/incremental has a fat top end but a very low median.

### Cited Findings

Release volume
- 2025: 19,606 to ~21,400 releases depending on counter and snapshot date (SteamDB 19,606 at 21 Dec 2025; Zukowski/VG Insights 20,282, +11% vs 2024; GameDiscoverCo 20,558; later SteamDB figure 21,185-21,248) — [Game Dev Report, Dec 2025](https://gamedevreport.beehiiv.com/p/19-606-steam-games-made-16b-in-2025-most-made-0-but-that-s-not-a-problem); [SteamPageAnalyzer, Nov 2026](https://www.steampageanalyzer.com/blog/median-steam-game-2026); [GamingOnLinux, 18 Nov 2026](https://www.gamingonlinux.com/2026/11/steam-is-officially-drowning-in-game-releases/)
- 2026: 21,388 releases by 16 Oct 2026, already exceeding all of 2025 (21,248); ~66 games/day vs 55/day in 2025 — [Kotaku, 16 Oct 2026](https://kotaku.com/steam-valve-slop-ai-genai-vibe-coding-pc-game-releases-2000746749)
- 2026: 27,286 releases "so far" as of 18 Nov 2026 vs 21,185 in 2025; peak month 3,738 releases in 2026 vs 2,415 in 2025 (SteamDB) — [GamingOnLinux, 18 Nov 2026](https://www.gamingonlinux.com/2026/11/steam-is-officially-drowning-in-game-releases/)
- H1 2026 was ~12,000 releases, +19% YoY; weekly records of 720 (24-30 Aug 2026), then 757, then a reported 1,656 in one week (YTD 24,513 at that point) — [Invenglobal labs](https://labs.invenglobal.com/articles/25520/new-steam-releases-hit-record-high-of-720-in-one-week-averaging-103-per-day); [Invenglobal](https://www.invenglobal.com/articles/28193/weekly-steam-releases-surpass-1656-more-than-doubling-previous-record)
- Games with an AI disclosure on Steam: 4,682 in 2025 vs 13,445 in 2026 so far (SteamDB, 18 Nov 2026), i.e. ~22% of 2025 releases and ~49% of 2026 releases by my arithmetic — [GamingOnLinux](https://www.gamingonlinux.com/2026/11/steam-is-officially-drowning-in-game-releases/)
- More than half of 2026 releases had fewer than 10 user reviews and ~3,073 had none (SteamDB, relayed by 3DNews, Oct/Nov 2026) — [3DNews](https://3dnews.ru/1150062/menee-chem-za-desyat-mesyatsev-2026-goda-v-steam-uge-vishlo-bolshe-igr-chem-za-ves-2025y)
- Valve's build review, normally 3-5 business days, was "taking up to 12 business days" in Nov 2026 due to volume and re-reviews — [GamingOnLinux](https://www.gamingonlinux.com/2026/11/steam-is-officially-drowning-in-game-releases/)
- Kotaku attributes the surge partly to vibe-coded / gen-AI games and notes Steam offers no filter to exclude AI-declared games from new-release lists (Oct 2026) — [Kotaku](https://kotaku.com/steam-valve-slop-ai-genai-vibe-coding-pc-game-releases-2000746749)

Median and distribution
- Gamalytic: median revenue of a 2025 Steam release was $249 (Oct 2025 snapshot; 2024 cohort: $222) and $318 by Dec 2025; 23.4% of 2025 releases made over $5k. Total Steam revenue ~$16.2B in 2025 (vs ~$15B in 2024) — [Game Dev Report, 21 Dec 2025](https://gamedevreport.beehiiv.com/p/19-606-steam-games-made-16b-in-2025-most-made-0-but-that-s-not-a-problem); [SteamPageAnalyzer](https://www.steampageanalyzer.com/blog/median-steam-game-2026)
- Gamalytic Oct 2025 snapshot (secondhand): of ~13,000 games launched in 2025 to that date, ~40% had not recouped the $100 Steam fee, ~66% earned under $1,000, and ~8% had cleared $100,000 — [Gaming Amigos](https://www.gamingamigos.com/post/13k-games-steam-2025-sold). Other secondary write-ups give 9.9% at $50k+ and only 1.8% above $100k — [game-developers.org](https://game-developers.org/steam-paradox-2025-revenue-volume) (conflict unresolved; the 1.8% figure may use a different measure)
- Review-multiplier model (WeLoveIt/VaporLens, 35x, paid games with at least 1 review, read 2 Nov 2026): median lifetime gross by release year 2019 $3,668; 2022 $3,147; 2023 $2,790; 2024 $2,517; 2025 $2,302; 2026 so far $1,677. Including unreviewed paid games the 2025 median drops to ~$1,660 — [SteamPageAnalyzer](https://www.steampageanalyzer.com/blog/median-steam-game-2026)
- The two estimation methods differ by 7-11x for 2024-2025 cohorts and the discrepancy is unresolved; ~$700-$2,200 is what reaches the developer at the median after Valve's cut and refunds under the more generous model — [SteamPageAnalyzer](https://www.steampageanalyzer.com/blog/median-steam-game-2026)
- Zukowski tiers (gross lifetime): Bronze $0-10k, Silver $10k-249k, Gold $250k-999k, Diamond $1M+ — [How To Market A Game benchmarks](https://howtomarketagame.com/benchmarks/). $10k sits at about the 68th percentile; for the 2019 cohort the 80th percentile was ~$34k and the 90th ~$198k (VG Insights via Zukowski, older data) — [SteamPageAnalyzer](https://www.steampageanalyzer.com/blog/median-steam-game-2026)
- Reviews: 48.7% of 2025 releases had fewer than 10 reviews at year end (43.56% in 2024); 1,000+ reviews: 2.99% of 2025 releases (608 of 20,282), vs 2.44% in 2024; 500+ reviews ~6.2%; $1M+ gross ~1.5% (just over 300 games, Alinea) — [SteamPageAnalyzer](https://www.steampageanalyzer.com/blog/median-steam-game-2026)
- Only 3,186 of 19,606 2025 releases passed 100 reviews; 9,550 had under 10 — [Game Dev Report](https://gamedevreport.beehiiv.com/p/19-606-steam-games-made-16b-in-2025-most-made-0-but-that-s-not-a-problem)
- Median launch price of all priced Steam games: $4.99 (2025), $5.99 (2026 so far); median price of top-50 sellers by units fell from $19.50 (Feb 2023) to $15.64 (Oct 2025) (GameDiscoverCo) — [SteamPageAnalyzer](https://www.steampageanalyzer.com/blog/median-steam-game-2026)

Genre odds (Flockbay Steam catalogue query, read 2026-12-09; window = releases Dec 2023-Dec 2025; "hit" = 1,000+ Steam reviews, roughly $150k gross; ranges are the tool's low-high estimates; tool output, no public URL)
- Baseline, all Steam releases in window: 4.2% of 37,003 reached 1,000+ reviews; with a demo before launch: 5.5% of 6,240.
- Idler: 1,589 releases, 86 hits (5.4%); median gross $409-$2,294; 18-28% past $10k; 4-9% past $100k. With pre-launch demo: 10 of 252 (4.0%).
- Incremental (tag as accepted by the tool): 2,269 releases, 80 hits (3.5%, below baseline); median gross $219-$1,248; 12-21% past $10k; 2-7% past $100k. With demo: 10 of 315 (3.2%).
- Roguelike Deckbuilder: 363 releases, 33 hits (9.1%); median gross $3,762-$18,548; 41-62% past $10k; 13-25% past $100k. With demo: 14 of 136 (10.3%).
- Horror + Pixel Graphics: 699 releases, 39 hits (5.6%); median gross $567-$3,129; 21-33% past $10k; 7-12% past $100k. With demo: 9 of 145 (6.2%).
- Cozy + Pixel Graphics: 169 releases, 16 hits (9.5%); median gross $2,533-$12,525; 33-53% past $10k; 11-21% past $100k. With demo: 7 of 60 (11.7%).
- Other-genre medians (WeLoveIt/VaporLens, reviewed paid games only): 2D Platformer 2025 median $1,048 (6% ever clear $100k); Arcade $973 (6%); Action $1,570 (13%); Adventure $2,099 (14%); Visual Novel $4,017 (16%); Sandbox $4,196 (27%) — [SteamPageAnalyzer](https://www.steampageanalyzer.com/blog/median-steam-game-2026)

Idle / incremental / desktop-companion games
- A May 2026 benchmark report states the number of idle games on Steam grew fivefold in two years and calls incremental games "one of the fastest-growing segments on PC" (body paywalled) — [WN Hub, 27 May 2026](https://wnhub.io/news/stores-and-publishing/item-50959)
- AppMagic 2026 idle-on-Steam report: most idle titles are priced ~$3-$15; top earners include Rusty's Retirement (desktop bottom-of-screen idle, Apr 2024) >$4.5M and 880k+ copies; The Farmer Was Replaced >$6.8M total, 960k+ copies; Cast n Chill ~$6.8M, 550k+ copies; Spirit City: Lofi Sessions >$5.3M in 2025; Revolution Idle ~$3.1M in 2025; Scritchy Scratchy (Mar 2026) >$3M, 650k+ copies; Tower Wizard ~555k copies; Tiny Pasture (desktop idle) 600k+ copies; Bongo Cat (free desktop companion, Mar 2025) >$670k; Banana (free, Apr 2024) ~$90k; IdleOn (F2P) >$22M in 2025. No median given — [AppMagic](https://appmagic.rocks/research/idle-steam-games-2026?hl=en)

### Inferences
- A realistic planning number for a first small solo Steam game is $300-$3,000 gross lifetime; the chance of clearing $10k gross is roughly 20-35% overall and under 10% for $100k, and these are probabilities for all releases including well-marketed team projects, so a part-time first-timer sits below them.
- The idle/incremental tags are now crowded (1,589 Idler and 2,269 Incremental releases in two years; 5x growth) with medians ($409-$2,294 and $219-$1,248) at or below the Steam-wide median, and the Incremental tag's hit rate (3.5%) is below the all-Steam baseline; the famous hits are survivorship. Its attraction is low scope (weeks to a few months of work, $3-$7 price), not high odds.
- Roguelike deckbuilder and cozy+pixel tags show the best hit rate and median of the four combos checked, but tags are partly self-selecting (more serious projects use them) and deckbuilders demand a lot of content/balance work.
- Volume growth in 2026 is mostly low-effort and AI-assisted releases; the practical consequences for a new entrant are slower Valve review, weaker "new release" visibility, and greater reliance on pre-launch wishlists and algorithmic features rather than the release list.
- Flockbay's 4.2% baseline for 1,000+ reviews is higher than Zukowski's ~2.5-3.0% per year; the catalogue or window differs, so use the relative ratios between genres rather than the absolute levels.

### Gaps
- No source gave a clean Gamalytic share for the $10k threshold for 2025/2026 releases; the best proxies are Zukowski's "68th percentile = $10k" (older cohorts) and Gamalytic's 23.4% above $5k.
- No 2026-cohort median from Gamalytic or VG Insights was found; the only 2026 figure ($1,677, review-multiplier model) is immature because games are young.
- No dataset isolates solo-developer or part-time releases; all medians mix studios and hobbyists.
- The 1,656-releases-in-a-week figure and the jump from 21,388 (16 Oct) to 27,286 (18 Nov) could not be verified against SteamDB directly; SteamDB counts get revised.
- No hard data on the "desktop companion / bottom-of-screen" sub-niche beyond the named hits; number of failed entrants unknown.
- I did not retrieve GameDiscoverCo or Zukowski posts specific to "small games priced $3-10"; claims about that strategy are not sourced here.

## 2. Mobile and web/HTML5 games for a solo developer in 2026

### Takeaway
Ad-only hypercasual without a publisher looks unviable for a solo dev: blended ARPDAU is cents, eCPMs are drifting down, and the model depends on paid user acquisition at $0.30-$1.20 CPI. Web portals (Poki, CrazyGames) are the more accessible no-UA route with roughly 50-70% developer shares, but no reliable public data on typical solo earnings was found.

### Cited Findings
- Hypercasual is described as "an advertising business at a blended $0.03-$0.08 [ARPDAU] whose eCPM base is eroding"; casual Android rewarded eCPM fell from $3.60 (H1 2023) to $3.02 (H1 2025) — [Genzopia hyper-casual statistics 2026](https://www.genzopia.com/blog/hyper-casual-games-statistics-2026) (aggregator blog; underlying sources not checked)
- Publisher-ready hypercasual benchmarks cited: ~40% D1 / ~10% D7 retention and CPI ~$0.30-$0.50 before a publisher scales the title; other guides cite $0.60-$1.20 CPI — [Genzopia](https://www.genzopia.com/blog/hyper-casual-games-statistics-2026); [Mega Digital CPI guide](https://megadigital.ai/en/blog/cpi-mobile-game-guide/) (vendor marketing)
- The market has shifted to hybrid-casual (ads plus IAP and meta-progression); hybrid-casual IAP revenue reported at $4.2B in 2025, +20% (attributed to Sensor Tower) — [Genzopia](https://www.genzopia.com/blog/hyper-casual-games-statistics-2026)
- Rewarded-video eCPM ranges quoted at $8-$18 tier-1 and $3-$8 emerging markets, up to $10-$50 in optimistic guides — [Helpshift playbook](https://www.helpshift.com/blog/hyper-casual-games-marketing/) (vendor source; treat as upper bounds)
- Poki: 50/50 revenue split on players arriving via Poki.com or Poki marketing; developer keeps revenue from its own traffic; web exclusivity is Poki's "preferred way of working", with a flat-fee licence as the non-exclusive option; Poki is curated/invite-style rather than open upload — [Playgama comparison](https://playgama.com/blog/business-faqs/poki-vs-crazygames-vs-gamedistribution-revenue-share/); [Cinevva guide](https://app.cinevva.com/guides/web-game-monetization)
- CrazyGames: no official split in the docs; terms for its 2026 GameMaker web jam list developers keeping 60% of ad revenue and 70% of in-game purchase revenue; monthly payouts via Tipalti with a EUR 100 minimum — [Cinevva CrazyGames guide](https://app.cinevva.com/guides/publish-game-crazygames); [Playgama](https://playgama.com/blog/business-faqs/poki-vs-crazygames-vs-gamedistribution-revenue-share/)
- Poki published a "State of Web Gaming 2026" report on 25 Jun 2026 (not read) — [Poki blog](https://poki.com/blog/state-of-web-gaming-report-2026)
- itch.io as a storefront for small premium games is thin: one developer whose game sold ~113,000 copies on Steam reported 17,000 views, 414 sales and $706.73 total on itch.io — [itch.io devlog, "itch.io sales reality check"](https://itch.io/devlog/1142956/itchio-sales-reality-check-and-why-it-doesnt-mean-your-game-is-bad.amp) (figure via search summary; not page-verified)
- itch.io staff say they do not publish aggregate sales data — [itch.io community post](https://itch.io/post/1339196)

### Inferences
- With ARPDAU of $0.03-$0.08, a hypercasual game needs on the order of 10,000+ daily active users to make a few hundred dollars a month; getting there organically on Google Play/iOS in 2026 is unlikely, and paid UA requires capital and analytics that defeat the "automated, no clients" goal.
- Web portals are the best fit among these for Godot HTML5 exports and short dev cycles (no UA, platform brings traffic), but acceptance at Poki is gatekept and CrazyGames income is traffic-dependent; expect a long tail of near-zero titles.
- itch.io is a poor primary store for paid games (under 1% of the Steam result in the one documented comparison) but a workable store for assets and tools (see next section).

### Gaps
- No reliable 2025-2026 public data on what a typical solo developer earns per game on Poki or CrazyGames (per-play RPMs, median monthly payout).
- No data found on premium (paid-upfront) small games on Google Play for solo devs in 2026.
- Mobile sources found were mostly vendor or SEO blogs; no primary Sensor Tower/AppMagic/GameAnalytics figures were retrieved.
- Poki's and CrazyGames' primary developer-terms pages were not fetched directly; splits above are via third-party guides.

## 3. Game assets as products: earnings, marketplaces, AI policy and buyer sentiment

### Takeaway
Public evidence says a single pixel-art pack on itch.io typically earns tens to a few hundred dollars a year, with income driven by catalogue size, sales events, external promotion and reputation; top free/pay-what-you-want creators with large followings are extreme outliers. Every major marketplace now requires AI disclosure, buyers can filter AI assets out on Fab, itch.io delists untagged AI assets, and gamer/developer sentiment toward visible AI art in 2026 is hostile enough that an AI-labelled art pack starts at a commercial disadvantage.

### Cited Findings

Revenue shares and store status
- Unity Asset Store: 70% to publisher / 30% to Unity, no listing fee; payouts monthly (PayPal) or quarterly (bank), USD only — [Generalist Programmer 2026 guide](https://generalistprogrammer.com/tutorials/unity-asset-store-selling-guide-revenue); [Unity Manual: payouts](https://docs.unity3d.com/Manual//AssetStorePayouts.html)
- Fab (Epic): 88% to seller / 12% to Epic — [tech-insider 2026 comparison](https://tech-insider.org/unity-asset-store-vs-fab-vs-cgtrader-2026/) (secondary)
- itch.io: open revenue sharing, default 10% to itch.io and adjustable (creator can set it to 0%) — [steampageanalyzer indie sales statistics](https://www.steampageanalyzer.com/blog/indie-game-sales-statistics) (secondary); on a $4.99 sale itch.io takes 10%, the payment processor takes a fee, and US tax withholding can apply to non-US sellers — [itch.io devlog, Indie Profit Calculator](https://mardlihabibi.itch.io/indie-profit-calculator/devlog/1807351/i-built-a-free-calculator-to-see-what-you-really-keep-from-an-itchio-sale)
- Godot Asset Store (store.godotengine.org) launched in 2026 to replace the old Asset Library, with full editor integration in Godot 4.7; as of May 2026 coverage it did not permit direct sales, with paid assets planned to roll out later (selected creators first). No official revenue share published — [Godot Engine announcement](https://godotengine.org/article/introducing-the-godot-asset-store/); [80 Level](https://80.lv/articles/godot-is-launching-a-new-asset-store-to-replace-the-old-asset-library); [PocketGamer.biz](https://www.pocketgamer.biz/game-engine-godot-rolls-out-asset-store-in-early-beta)

Earnings evidence (all self-reported or page-visible; small sample)
- Indie_Vova, "Dungeons&Pixels" 32x32 RPG pack on itch.io: first paid pack, ~2 months solo development, priced $5.99; after almost 6 months: $500+ total revenue, 10,000+ page views, 157 followers. Most revenue came from sales events (Black Friday 50% off, Winter Sale ~40% off) rather than launch week; visibility dropped quickly after leaving "New & Popular"; external traffic from Reddit, X and Discord described as crucial; devlogs gave small boosts — [itch.io postmortem devlog](https://indie-vova.itch.io/dungeons-and-pixels-starter-pack/devlog/1331048/postmortem-6-months-after-releasing-my-first-pixel-art-asset-pack-on-itchio-50-anniversary-sale) (posted roughly early 2026 by relative date)
- Matthew L. Hornbostel (texture/asset creator with many packs): "making about $20-30 a month on itch lately in sales", described as more than ever before, while "working 30+ hours on itch content minimum every month the past two years", plus $5-6/month ad spend; says itch is not viable as sole income (post ~2024) — [itch.io post](https://itch.io/post/11153296)
- Another itch.io creator estimated a quality asset makes "about 30-50 euros per year" and advised designing packs to be worth ~$5 — [itch.io community post](https://itch.io/post/15365505) (figure via search summary; exact post among a cluster of replies, not individually verified)
- Outlier at the top: Anokolisa's permanently free 16x16 top-down RPG tileset shows $64,332 raised from 3,591 contributors (average $17.91) against a $9,000 goal, 1,583 ratings at 4.9 stars, tagged "No generative AI was used" (page read Dec 2026; lifetime cumulative, publish date not shown) — [itch.io page](https://anokolisa.itch.io/free-pixel-art-asset-pack-topdown-tileset-rpg-16x16-sprites)
- Mid-tier example: Seliel the Shaper's "Royal Garden" paid tileset showed $751.84 raised from 41 contributors (average $18.33) toward a $1,000 goal — [itch.io page](https://seliel-the-shaper.itch.io/royal-garden) (via search snippet)
- Unity Asset Store: one publisher reported $56 in the first month and $316.80 over six months — [dev.to / Exoa publisher guide](https://dev.to/exoa/how-to-publish-a-unity-asset-to-the-asset-store-the-complete-publisher-guide-4iei) (figure via search summary). Unsourced guide estimates: hobbyist with 1-2 simple assets $50-$200/month; a well-reviewed $20-$40 asset $200-$800/month in year one; top assets $2,000-$8,000/month — [Generalist Programmer](https://generalistprogrammer.com/tutorials/unity-asset-store-selling-guide-revenue); [tech-insider](https://tech-insider.org/unity-asset-store-vs-fab-vs-cgtrader-2026/) (no methodology; treat as marketing-grade)

AI policies as of late 2026
- Steam: AI disclosure is mandatory in the Content Survey (pre-generated and live-generated), in force since Jan 2024. In mid-January 2026 Valve rewrote the form to focus on AI-generated content "consumed by players" (art, audio, text shipped in the game or store page); AI-powered development tools used for efficiency (e.g. code assistants) are exempt. Disclosures are shown on the store page — [PC Gamer](https://www.pcgamer.com/software/ai/steam-updates-ai-disclosure-form-to-specify-that-its-focused-on-ai-generated-content-that-is-consumed-by-players-not-efficiency-tools-used-behind-the-scenes/); [GamingOnLinux, Jan 2026](https://gamingonlinux.com/2026/01/valve-tweak-steam-ai-disclosure-form-for-developers-to-clarify-its-for-content-consumed-by-players); [TechPowerUp, 16 Jan 2026](https://www.techpowerup.com/345302/steam-ai-disclosure-gets-clarification-for-ai-in-dev-tools)
- itch.io: AI Disclosure field (Graphics / Sound / Text & Dialog / Code) introduced Nov 2024 and "required for all asset creators"; "Failure to tag your asset page may result in delisting"; untagged generative-AI assets, including ones modified afterwards, are not eligible for browse indexing; tagged projects get an "AI Generated" label with sub-tags and others get "No AI"; classic procedural generation needs no tag — [AssetForgeIndex summary, checked 15 Oct 2026](https://assetforgeindex.com/policies/itch-io), citing primary pages [itch.io quality guidelines](https://itch.io/docs/creators/quality-guidelines) and [itch.io generative AI disclosure thread](https://itch.io/t/4309690/generative-ai-disclosure-tagging)
- Fab: publishers must flag assets made with a generative AI program as "Created with AI" (policy announced May 2025); "Content that's not identified properly with the 'Created with AI' setting violates Fab terms"; Epic can set the flag itself and removes intentionally misclassified content; buyers can hide "Created with AI" assets via content preferences in search — [AssetForgeIndex Fab summary](https://assetforgeindex.com/policies/fab), citing [Epic forum announcement](https://forums.unrealengine.com/t/update-on-products-generated-with-ai/2523501)
- Unity Asset Store: no single clearly published AI labelling policy was found; secondary guides say AI content is allowed if disclosed and that submissions lacking "professional value" are rejected. The EULA (Dec 2024) bars using purchased assets as "inputs for artificial intelligence or machine learning model programs" without consent — [AssetForgeIndex](https://assetforgeindex.com/policies/fab); [tech-insider](https://tech-insider.org/unity-asset-store-vs-fab-vs-cgtrader-2026/)
- Godot Asset Store: AI disclosure required at submission — [AssetForgeIndex platform guide](https://assetforgeindex.com/guides/platform-ai-policies)

Buyer and player sentiment toward AI art (2026)
- Bloomberg (25 Feb 2026) reported AI mistakes "infuriating gamers" as developers seek savings — [Bloomberg](https://www.bloomberg.com/news/articles/2026-02-25/ai-mistakes-are-infuriating-gamers-as-developers-seek-savings)
- PC Gamer: "a touch of AI is all it takes to trigger backlash" against a promising indie — [PC Gamer](https://www.pcgamer.com/gaming-industry/steam-week-in-review-a-touch-of-ai-is-all-it-takes-to-trigger-backlash-as-a-promising-new-indie-falls-afoul-of-slop-skeptics/)
- Kotaku covered gen-AI art in demos at the Feb 2026 Steam Next Fest as a point of contention — [Kotaku](https://kotaku.com/steam-next-fest-feb-2026-gen-ai-art-demos-2000673280)
- A developer (Shrine's Legacy) received negative Steam reviews after being falsely accused of using generative AI; users demanded proof of hand-made work (Apr 2026) — [Plagiarism Today](https://www.plagiarismtoday.com/2026/04/07/game-developer-falsely-accused-of-using-ai/)
- Counter-example: a first-time solo developer's roguelike that used generative AI reportedly grossed ~$1.3M on Steam in its first week (developer self-reported) "despite gen AI use" — [GamesRadar](https://www.gamesradar.com/games/roguelike/a-solo-developers-first-game-made-usd1-3-million-on-steam-in-a-week-despite-gen-ai-use/); [Tech4Gamers](https://tech4gamers.com/a-solo-dev-vibe-coded-game/)

### Inferences
- The one fully documented pack ($500 in 6 months for 2 months of work) implies well under $5/hour before considering promotion time; asset income only becomes meaningful with a catalogue of many consistent packs, repeated sales-event participation and an audience, i.e. years of compounding.
- AI-generated art packs face a triple penalty: mandatory labelling everywhere, buyer-side filters (Fab) and browse/delisting rules (itch.io), and downstream liability for buyers, since a game shipping AI art must itself disclose on Steam. Buyers who want a clean "No AI" Steam page have a direct reason to avoid AI-labelled packs.
- AI-assisted code products (plugins, tools, generators) do not carry this penalty: Steam's Jan 2026 change exempts AI dev tooling, and itch.io's "Code" sub-tag is far less stigmatised than "Graphics".
- For this developer's toolkit, the defensible art path is AI-assisted workflows with substantial manual pixel work, truthful disclosure, and positioning on consistency/completeness (full autotile sets, animations, engine-ready Godot resources) rather than volume; mass prompt-generated packs compete with a flood and with free packs such as Anokolisa's.
- Godot's official store not yet selling paid assets (as last confirmed mid-2026) means itch.io remains the main paid channel for Godot-specific products; being early when paid listings open could be an advantage, but that is speculative.

### Gaps
- No aggregate marketplace data exists publicly (itch.io refuses to publish; Unity and Epic do not break out publisher earnings); all earnings evidence is anecdotal and skewed to people willing to post.
- No public revenue reports found for Fab sellers, GameDev Market, or Humble bundles for small 2D creators in 2025-2026.
- Could not confirm a reported November 2026 itch.io purge of bulk AI uploads or a September 2026 Fab clarification on prompt-only assets; both appeared only in low-quality secondary pages.
- No quantitative 2026 survey of asset buyers' (developers') willingness to buy AI-labelled packs was found; sentiment evidence is incident-based news about players.
- Whether "AI-assisted then heavily hand-edited" pixel art must carry the AI tag: itch.io says modified AI output still counts; Fab does not define the boundary.
- Current status (Dec 2026) of paid listings on the Godot Asset Store was not confirmed.

## 4. Developer tools for game makers (Godot addons, editor plugins, generators, small paid tools)

### Takeaway
I found almost no public revenue evidence for paid Godot addons or small itch.io dev tools; the visible signals (prices of $8-$15 and single-digit rating counts on many listings) suggest small volumes, with the Godot ecosystem culturally oriented toward free/open-source addons.

### Cited Findings
- Paid Godot tools exist on itch.io at modest prices; one listing in the top-rated paid Godot development tools shows $15 with 4 total ratings — [itch.io top rated paid Godot dev tools](https://itch.io/tools/top-rated/store/tag-development-tool/tag-godot)
- Example of recent paid Godot releases: "Progression Vault" save/recovery toolkit at $14.99 and "Workshop" crafting UI at $7.99; no sales figures disclosed — [itch.io release announcement](https://itch.io/t/7632819/godot-saverecovery-toolkit-editable-crafting-ui-two-paid-releases)
- The official Godot Asset Store launched in 2026 without paid sales initially; paid assets are on the roadmap — [Godot Engine](https://godotengine.org/article/introducing-the-godot-asset-store/); [PocketGamer.biz](https://www.pocketgamer.biz/game-engine-godot-rolls-out-asset-store-in-early-beta)
- Unity Asset Store remains the larger paid-tools market at a 70/30 split; guide-level estimates of $200-$800/month for a well-reviewed $20-$40 asset are unsourced — [Generalist Programmer](https://generalistprogrammer.com/tutorials/unity-asset-store-selling-guide-revenue)
- Steam's Jan 2026 AI disclosure revision exempts AI-powered development tools, so AI-written tool code carries no store disclosure burden for the buyer's game — [PC Gamer](https://www.pcgamer.com/software/ai/steam-updates-ai-disclosure-form-to-specify-that-its-focused-on-ai-generated-content-that-is-consumed-by-players-not-efficiency-tools-used-behind-the-scenes/)

### Inferences
- Tools are the product category where AI coding agents give the cleanest advantage (no art stigma, no buyer disclosure), but they carry a support burden (engine version churn, bug reports) that works against "largely automated".
- Low rating counts on paid Godot tools imply tens to low hundreds of sales for typical listings; at $8-$15 that is hundreds to low thousands of dollars lifetime. This is an inference from visible signals, not measured data.
- Standalone tools that are engine-agnostic (sprite/tileset processors, procedural generators, pixel-art utilities sold on itch.io and Steam) address a larger market than Godot-only addons, but I found no revenue figures to quantify that.

### Gaps
- No revenue post-mortems found for paid Godot addons, itch.io dev tools, or standalone tools such as PixelOver or Pixel Composer; my single search on this returned nothing usable.
- No data on Unity vs Godot vs Unreal tool sales per listing, or on tools-vs-art earnings on the Unity Asset Store.
- Unknown how AI coding agents are affecting demand for paid plugins (buyers may increasingly generate their own); no source addressed this.

## 5. Timelines and marketing requirements, and feasibility for a part-time solo developer

### Takeaway
Zukowski's benchmarks imply roughly 5,000-8,000 wishlists at launch for a Bronze/Silver outcome, earned mostly through a demo, Steam Next Fest and steady pre-launch visibility; low-tier games gain only 0-40 organic wishlists a week, so a part-time solo dev should plan months of store-page presence and accept that most small games will not reach those numbers.

### Cited Findings
- Wishlists at launch by eventual tier: Bronze ~5,000; Silver ~8,000; Gold ~50,000; Diamond ~90,000 (updated June 2026, when Valve launched the Personalized Calendar) — [How To Market A Game benchmarks](https://howtomarketagame.com/benchmarks/)
- Wishlists at Coming Soon page launch (Sept 2026 study): Bronze 23-68; Silver 79-441; Gold 134-1,575; Diamond 426-4,275. Organic wishlists per week: Bronze 0-40; Silver 15-120; Gold 100-700; Diamond 300-3,000 (2022 data) — [HTMAG benchmarks](https://howtomarketagame.com/benchmarks/)
- Steam Next Fest (Feb 2026 study, ~170 games): tiers by wishlists earned during the fest are Bronze 0-999; Silver 1,000-6,999; Gold 7,000-9,999; Diamond 10,000+ — [HTMAG benchmarks](https://howtomarketagame.com/benchmarks/)
- Feb 2026 Next Fest survey: 71 games entering with 0-999 wishlists gained a median of 322; 60 games entering with 1,000-9,999 gained a median of 1,006. Each title gets only one Next Fest — [presskit.gg field guide](https://presskit.gg/field-guides/how-to-build-steam-wishlist) (secondary; attribution among the search results not individually verified)
- Demo median playtime predicts tier: Bronze 7 minutes, Silver 18, Gold 38, Diamond 65 — [HTMAG benchmarks](https://howtomarketagame.com/benchmarks/)
- First-week wishlist conversion: median ~15% for games launching with under 5,000 wishlists, 20% for 5,000-39,999 (HTMAG); GameDiscoverCo week-one median 10.5% across ~420 games; Gamalytic month-one median ~27% — [HTMAG benchmarks](https://howtomarketagame.com/benchmarks/); [SteamPageAnalyzer](https://www.steampageanalyzer.com/blog/median-steam-game-2026)
- Discovery Queue impressions in the 10 days after launch: Bronze ~22,000; Silver ~126,000; Gold ~250,000; Diamond ~665,000 (Feb 2025 study) — [HTMAG benchmarks](https://howtomarketagame.com/benchmarks/)
- Silver tier ($10k-$249k) is characterised as "possibly profitable if you're solo or part-time", often stalling at 100-200 reviews — [games.gg roadmap summary of Zukowski](https://games.gg/news/indie-game-marketing-roadmap-stages/) (secondary)
- Pre-launch demos correlate with a higher hit rate: 5.5% of releases with a demo before launch reached 1,000+ reviews vs 4.2% of all releases (Dec 2023-Dec 2025) — Flockbay Steam catalogue query, 2026-12-09 (tool output, no URL)
- Valve review turnaround stretched to up to 12 business days in Nov 2026 — [GamingOnLinux](https://www.gamingonlinux.com/2026/11/steam-is-officially-drowning-in-game-releases/)
- For asset packs, the documented timeline was ~2 months build then six months to reach $500, with sales events and off-platform promotion doing most of the work — [Indie_Vova postmortem](https://indie-vova.itch.io/dungeons-and-pixels-starter-pack/devlog/1331048/postmortem-6-months-after-releasing-my-first-pixel-art-asset-pack-on-itchio-50-anniversary-sale)

### Inferences
- Worked example: 2,000 wishlists at launch x 15% first-week conversion = 300 copies; at $5 that is ~$1,500 gross in week one and perhaps $3,000-$5,000 lifetime, about $2,000-$3,500 net. That is a good outcome relative to the median and still a poor hourly rate for several months of part-time work.
- A part-time solo dev with no audience should expect Bronze-tier organic wishlist rates (0-40/week), meaning 2,000 wishlists requires either a Next Fest result above the median for low-entry games (322) or a hook that travels on short-form video/Reddit; marketing cannot be fully automated.
- AI coding agents shorten build time but not the store-page/demo/Next Fest calendar; a realistic minimum cycle for a small game is roughly 4-9 months from page launch to release if Next Fest (three per year) is used. This timeline is my estimate, not a sourced figure.
- The viable part-time strategy the data supports is several very small games (each a cheap lottery ticket with a demo and one Next Fest) rather than one long project; the Flockbay medians say most tickets return under $3k.

### Gaps
- No data found on short-form video (TikTok/Shorts) conversion to wishlists for small games in 2026.
- Did not retrieve Zukowski's post-June-2026 analysis of the Personalized Calendar's effect on small games, nor the Popular Upcoming wishlist threshold.
- No evidence on hours invested by part-time solo devs per released game, with or without AI agents.

## 6. Documented 2025-2026 examples of solo devs earning from small games or asset packs

### Takeaway
The documented wins are overwhelmingly outliers (five to nine figures) that tell little about median outcomes; the modest, more representative documented cases are the $500-in-six-months asset pack and the $20-30/month multi-year asset seller. Treat every named hit below as survivorship.

### Cited Findings
- Megabonk (solo dev) ~$27M and Schedule I (solo dev) ~$130M Steam gross in 2025 per Gamalytic; extreme outliers among 19,606 releases with a $318 median — [Game Dev Report, Dec 2025](https://gamedevreport.beehiiv.com/p/19-606-steam-games-made-16b-in-2025-most-made-0-but-that-s-not-a-problem)
- Rusty's Retirement (Mister Morris Games; small desktop idle farm, Apr 2024): >$4.5M, 880k+ copies and still in the 2025 idle top 15 — [AppMagic](https://appmagic.rocks/research/idle-steam-games-2026?hl=en)
- The Farmer Was Replaced (Timon Herzog with Metaroot; programming/automation idle, full release Oct 2025): >$6.8M total, 960k+ copies — [AppMagic](https://appmagic.rocks/research/idle-steam-games-2026?hl=en)
- Tower Wizard (small incremental): ~555k copies; Tiny Pasture (desktop idle): 600k+ copies; Scritchy Scratchy (Mar 2026): >$3M, 650k+ copies; Bongo Cat (free desktop companion, Mar 2025): >$670k — [AppMagic](https://appmagic.rocks/research/idle-steam-games-2026?hl=en)
- "Slotbound" by OptimaArch (first-time solo developer, started about a year before launch, used generative AI for visuals and parts of development): developer-reported ~$1.33M gross in its first week on Steam in 2026, with an all-time peak of 32,770 players — [GamesRadar](https://www.gamesradar.com/games/roguelike/a-solo-developers-first-game-made-usd1-3-million-on-steam-in-a-week-despite-gen-ai-use/); [Tech4Gamers](https://tech4gamers.com/a-solo-dev-vibe-coded-game/) (game name/details via search summaries; articles not fully readable)
- Tangy TD (Cakez77, four years of solo development): $245,123 gross / $197,847 net / 28,078 units in the first week (2026) — [games.gg](https://games.gg/news/solo-dev-breaks-down-in-tears-after-game-earns-250k-on-steam/); a separate report cites $600K in the first month for a four-year solo project — [The Gamer Scene, 16 Apr 2026](https://www.thegamerscene.news/news/2026-04-16-solo-dev-600k-steam) (likely the same game; not confirmed)
- Indie_Vova (itch.io pixel-art pack, 2 months of work): $500+ in ~6 months — [itch.io devlog](https://indie-vova.itch.io/dungeons-and-pixels-starter-pack/devlog/1331048/postmortem-6-months-after-releasing-my-first-pixel-art-asset-pack-on-itchio-50-anniversary-sale)
- Matthew L. Hornbostel (itch.io asset catalogue, 30+ hours/month for two years): $20-30/month (c. 2024) — [itch.io post](https://itch.io/post/11153296)
- Anokolisa (free 16x16 RPG tileset, hand-made, no AI): $64,332 lifetime from 3,591 voluntary contributors — [itch.io page](https://anokolisa.itch.io/free-pixel-art-asset-pack-topdown-tileset-rpg-16x16-sprites)

### Inferences
- The gap between the two ends (a $64k free tileset and a $20-30/month catalogue) is audience and quality; both are multi-year efforts and neither was automated.
- The outliers that fit this developer's tools (Rusty's Retirement, Tower Wizard, Tiny Pasture: small 2D/pixel idle games at low prices) show the ceiling of the small-game format, but they sit in a tag where the median gross is $409-$2,294.
- Slotbound shows AI-assisted solo games can succeed commercially despite backlash, but it is one case in a year with 13,000+ AI-disclosed releases, most of which sold almost nothing.
- Missing from the public record are the mid-range cases that matter most for a side-hustle ranking (solo part-timers making $5k-$30k/year); they probably exist in the Silver tier but rarely publish numbers.

### Gaps
- No verified 2025-2026 post-mortems were retrieved from r/gamedev, r/godot or r/IndieDev (search did not surface Reddit threads); mid-range part-time examples are therefore missing.
- No documented example of a solo dev earning meaningful income from AI-assisted or AI-generated asset packs was found.
- GDC State of the Industry 2026 was not retrieved; no figures from it are included.
- Slotbound and Tangy TD details rest on news aggregations of developer self-reports and were not verified against Gamalytic/SteamDB.
