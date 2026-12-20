# Cross-backend tests

`compose.yml` starts one container per database dbreg supports, plus an R
runner image with the client drivers (RPostgres, RMariaDB, odbc with the
Microsoft SQL Server and Simba Spark drivers, RSQLite, duckdb).
`inst/tinytest/test_backends.R` fits the same models on each backend and
checks them against fixest.

| Backend    | Container                         | R driver                         |
|------------|-----------------------------------|----------------------------------|
| DuckDB     | (in process)                      | duckdb                           |
| SQLite     | (in process)                      | RSQLite                          |
| PostgreSQL | `postgres:17`                     | RPostgres                        |
| MySQL      | `mysql:8.4`                       | RMariaDB                         |
| MariaDB    | `mariadb:11`                      | RMariaDB                         |
| SQL Server | `mssql/server:2022` (x86_64 only) | odbc + ODBC Driver 18            |
| Spark      | `apache/spark:4.2.0` Thrift server | odbc + Simba Spark (as Databricks) |

The local Spark container exercises cached temporary views through the
Thrift server. A Databricks SQL warehouse uses session temporary tables.
Matching the Spark version still leaves those two SQL paths to test.
Run the [Databricks tests](#databricks) separately for warehouse changes.
The Spark fixture uses SQL literals for uploads because `dbWriteTable()`
can fail or miswrite rows through the driver.

## Usage

```bash
make test-backends                                   # everything, inside Docker
DBREG_TEST_BACKENDS=postgres,spark make test-backends  # a subset
make backends-down
```

[Finch](https://runfinch.com) works too, and is used automatically when
`docker` isn't installed (or force it with `make test-backends RUNTIME=finch`).
Finch's compose has no `up --wait` and ignores healthchecks, so the test
harness retries each database connection for up to `DBREG_BACKEND_WAIT`
seconds (default 180); and since its `compose run` always needs a terminal and
doesn't see host environment variables, the Makefile builds the R image with
compose and starts it with `finch run`. Databricks credentials aren't passed
through in that case: run `DBREG_TEST_BACKENDS=databricks` from R on the host.

Or run R on the host against the published ports (you need the drivers
installed locally):

```bash
make backends-up
DBREG_TEST_BACKENDS=postgres,mysql Rscript -e 'pkgload::load_all(); tinytest::run_test_file("inst/tinytest/test_backends.R")'
```

To debug interactively:

```r
pkgload::load_all()
source("inst/tinytest/backends.R")
con = backend_connect("postgres")
```

`test_backends.R` exits early unless `DBREG_TEST_BACKENDS` is set, so CI and
`make test` skip it.

## Databricks

`DBREG_TEST_BACKENDS=databricks` runs the same tests on a Databricks SQL
warehouse or cluster of your own, through `odbc::databricks()`. It is never
part of `all`. On a SQL warehouse, the fixture is a session temporary table
and needs no catalog write permissions. On a cluster without session temporary
tables, set `DBREG_DATABRICKS_CATALOG` and `DBREG_DATABRICKS_SCHEMA` to a
writable test schema. Fixture creation fails if `dat` or `dat_ov` already
exists there.

```bash
export DATABRICKS_HOST=https://<workspace>.cloud.databricks.com
export DATABRICKS_TOKEN=<personal access token>     # or any credentials odbc::databricks() finds
export DBREG_DATABRICKS_HTTP_PATH=/sql/1.0/warehouses/<id>   # or DATABRICKS_SQL_PATH
export DATABRICKS_ODBC_DRIVER=<driver name or path> # optional, if odbc cannot discover the driver
export DBREG_DATABRICKS_CATALOG=<catalog>           # optional (clusters)
export DBREG_DATABRICKS_SCHEMA=<schema>             # optional (clusters)

# with R and the Databricks ODBC driver on the host
DBREG_TEST_BACKENDS=databricks DBREG_TEST_TRACE=1 Rscript -e 'pkgload::load_all(); tinytest::run_test_file("inst/tinytest/test_backends.R")'
# or in the R runner image, which has the driver
DBREG_TEST_BACKENDS=databricks make test-backends
```

A warehouse and a cluster take different paths (session temporary tables on
the first, cached temporary views on the second), so a change to the
temporary-table code is worth a run on each.
