if __name__ == "__main__":
    try:
        main()

    except Exception as exc:
        try:
            write_audits()

            dump("run_status.json", {
                "status": "failed",
                "failed_UTC": datetime.now(timezone.utc).isoformat(),
                "error_type": type(exc).__name__,
                "error": str(exc),
            })

        except Exception:
            pass

        print(
            f"\nRun interrupted. Available outputs: {OUT.resolve()}",
            flush=True,
        )

        raise