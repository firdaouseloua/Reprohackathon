from openpyxl import load_workbook

path = "experiments/pipeline2/reproduction_1pct/paper/Table_1.XLSX"

wb = load_workbook(
    path,
    read_only=True,
    data_only=True
)

print("Sheets:", wb.sheetnames)

for ws in wb.worksheets:
    print("\n" + "=" * 70)
    print("Sheet:", ws.title)
    print("Rows:", ws.max_row)
    print("Columns:", ws.max_column)
    print("=" * 70)

    for i, row in enumerate(ws.values):
        print(row)
        if i >= 7:
            break

wb.close()
