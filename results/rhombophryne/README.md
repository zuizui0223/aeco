# Rhombophryne の記録監査

[PR 44](https://github.com/zuizui0223/aeco/pull/44) の旧属を事後選択した探索解析。原データを変更せず種名と形質を別々に監査した。

## 形質と分類

[ASW Cophylinae](https://amphibiansoftheworld.amnh.org/Amphibia/Anura/Microhylidae/Cophylinae) と [Scherz et al. 2026](https://flore.unifi.it/bitstream/2158/1481352/1/Scherz_et_al_VertZool_2026_compressed.pdf) を参照。旧29種は Rhombophryne 12、Stumpffia 15、Anilany helenae、Plethodontohyla alluaudi に分かれる。strict11 は配列ラベルの懸念が報告された R. mangabensis を除く。種名の対応は既存レコードの再分類で、標本再同定や新記載種への分布の再配分は行っていない。

Scherz et al. は Rhombophryne の巣材や発生様式が未解明と報告。R. testudo の巣穴の幼体だけでは泡巣と認定できない。[Rakotoarison et al. 2017](https://www.markscherz.com/wp-content/uploads/Rakotoarison_26_new_Stumpffia_VertebrateZoology_2017_reducedsize150dpi.pdf) も Stumpffia の泡巣は普遍的でないと指摘。以下は旧コードへの感度分析。未確認の12種の巣材をすべて未知にすると、いずれの根状態も最少0変化で識別不能。記録不足は形質の欠如と異なる。

## 手法

audit.csv の新名、旧名の順で樹に照合。trees.csv は対応した種だけに刈り込んだ樹で地表0、地中1とした等コスト最節約復元。旧29種集合の根は狭義属の祖先とは限らない。変異があれば保有数固定の9999置換で最少変化数の下側確率を求めた。多分岐を固定。S3と100樹は[Portikらの配布元](https://github.com/nhm-herpetology/frog-phylogeny)から取得。

effects.csv は PR 44 の固定格子・ブロック均等重みで、地域別に種を分けた際の期待構造数の減少を無作為な同規模分割と比べた指標。除外の前後で参照集団を再計算。inside は除外種が1種以上いる格子、outside は残り。地理確認には東経43–51度、南緯11–26度のマダガスカル周辺矩形を使用。国境による判定や標本点での繁殖確認は行っていない。

geography.csv は科、分布サイズ階級、構造数、総カテゴリー数が同じ種の間で分布図と主地域を一緒に499回交換。各回の除外前後差が観測以上となる上側確率を加算補正した。マダガスカル固有の環境効果や近縁性の独立効果を推定する設計ではない。確率は探索的で多重比較未補正。再実行にはワークフロー記載の入力artifactが必要。

## 結果と前回の解釈の訂正

[Actions](https://github.com/zuizui0223/aeco/actions/runs/50590442959) の成果物 SHA256 は ba96ddbcf57980ad697afcef8006fa9732333562e5ff5108a8f5ae3be7681840。

旧29種でS3では2変化、根は地表、p=0.0001。100樹では地表44、地中6、両義50。S3では R. mangabensis が Stumpffia 内に入る。狭義12種と感度解析11種は全100樹で地中、0変化。すべて同じ入力なので保守性を検定できない。旧集合での集中は属の違いとほぼ重なる。

旧29種の225種×セル記録、狭義12種の88種×セル記録は全て矩形内。狭義12種除外で200/100 kmの指標は20.6/18.9%減少し、地図交換の上側確率は各0.002。除外効果の92.1/95.5%は分布域外の参照集団の変化。旧29種の52.1/45.7%減少を単一属の局所的寄与と解釈することはできない。未確認の旧29種を丸ごと除外しても指標は0.05561/0.04818残る。これは固定格子での感度分析で、残差の有意性までは判定していない。
