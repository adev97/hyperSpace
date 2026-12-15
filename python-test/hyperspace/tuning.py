"""World-coordinate, baseline-subtracted responses by stimulus heading."""
import pandas as pd


def heading_table(data, speed):
    v = data["speeds"].tolist().index(speed)
    return pd.DataFrame(data["change"][:, :, v], index=pd.Index(data["ids"], name="cluster_id"),
                        columns=pd.Index(data["headings"], name="world_heading_deg"))
