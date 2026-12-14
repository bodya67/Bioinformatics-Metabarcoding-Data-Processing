# Биоинформатика: обработка метабаркодинговых данных

Учебные данные к курсу на Stepik и всё, что получается при их обработке.

## Как скачать

Нажмите зелёную кнопку **Code → Download ZIP** вверху страницы и распакуйте архив. Если у вас есть git, можно так:

```
git clone https://github.com/bodya67/Bioinformatics-Metabarcoding-Data-Processing.git
```

## Что внутри

```
data/                          данные, с которыми вы работаете в курсе
├── reads/
│   ├── illumina/              риды Illumina MiSeq 2×300, 5 проб (модуль 2)
│   └── pacbio/                риды PacBio, 5 проб (модуль 3)
└── analysis/
    ├── full_table.tsv         таблица ASV с таксономией: 138 проб и два контроля (модуль 4)
    └── mapping.tsv            описание проб и факторы среды (модуль 4)

course results/                что должно получиться, чтобы было с чем сверить
├── preproc_il.R               код модуля 2
├── make_ftable_il.R
├── preproc_pb.R               код модуля 3
├── make_ftable_pb.R
├── preproc/
│   ├── illumina/              результаты модуля 2: ASV, таксономия, итоговая таблица, графики
│   └── pacbio/                результаты модуля 3: ASV, 18S, таксономия, итоговая таблица, графики
│       ├── err_pacbio.rds     готовая модель ошибок
│       └── dd_pacbio.rds      готовый результат шумоподавления
├── analysis/                  код и результаты модуля 4: analysis.R и папка finish_vis
└── vsearch-2.32.0-linux-x86_64/   программа vsearch для Linux
```

Рабочая папка в R для модулей 2 и 3 — `data`, для модуля 4 — `data/analysis`.

Если какой-то шаг у вас не считается, можно взять готовый файл из `course results` и идти дальше.

Модель ошибок и шумоподавление для PacBio у нас на 16 потоках считались 2,5 и 4 часа. Вместо `learnErrors()` и `dada()` из урока 3.2 можно загрузить готовые объекты (путь от рабочей папки `data`):

```r
err <- readRDS('../course results/preproc/pacbio/err_pacbio.rds')
dd <- readRDS('../course results/preproc/pacbio/dd_pacbio.rds')
```

## Чего здесь нет

- **База PR2** и **vsearch для Windows и macOS.** Их скачивают с официальных страниц, ссылки есть в уроке 2.4:
  - [PR2 5.1.1](https://github.com/pr2database/pr2database/releases/tag/v5.1.1), файл `pr2_version_5.1.1_SSU_UTAX.fasta.gz`;
  - [vsearch 2.32.0](https://github.com/torognes/vsearch/releases/tag/v2.32.0), архив для вашей системы.
- **Промежуточные риды:** после срезания праймеров и после фильтрации. Их создаёт код курса.
