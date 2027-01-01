#include <set>

#include "gmock/gmock.h"
#include "gtest/gtest.h"

#include "ParamHandler.hpp"
#include "Utilities/utilities.h"

TEST(YAML, yaml_category_read) {
  ParamHandler paramHandler(getConfigDirectoryPath() + "test-yaml.yaml");
  EXPECT_TRUE(paramHandler.fileOpenedSuccessfully());
  double c1p1, c2p1;
  std::vector<double> c1p2, c2p2;
  EXPECT_TRUE(paramHandler.getValue("category-1", "parameter-1", c1p1));
  EXPECT_TRUE(paramHandler.getValue("category-2", "parameter-1", c2p1));
  EXPECT_TRUE(paramHandler.getVector("category-1", "parameter-2", c1p2));
  EXPECT_TRUE(paramHandler.getVector("category-2", "parameter-2", c2p2));

  EXPECT_TRUE(c1p1 == 12.);
  EXPECT_TRUE(c1p2[0] == 1.);
  EXPECT_TRUE(c1p2[1] == 2.);
  EXPECT_TRUE(c1p2[2] == 3.);
  EXPECT_TRUE(c1p2.size() == 3);

  EXPECT_TRUE(c2p1 == 23.);
  EXPECT_TRUE(c2p2[0] == 2.);
  EXPECT_TRUE(c2p2[1] == 3.);
  EXPECT_TRUE(c2p2.size() == 2);

  EXPECT_FALSE(paramHandler.getValue("notARealKey", c1p1));
  ParamHandler badHandler("not-a-real-file.potato");
  EXPECT_FALSE(badHandler.fileOpenedSuccessfully());
}

TEST(YAML, terrain_fields_are_unique) {
  const auto terrain =
      dynacore_YAML::LoadFile(getConfigDirectoryPath() + "default-terrain.yaml");
  for (auto element = terrain.begin(); element != terrain.end(); ++element) {
    std::set<std::string> fields;
    const auto params = element->second;
    for (auto it = params.begin(); it != params.end(); ++it) {
      const auto key = it->first.as<std::string>();
      EXPECT_TRUE(fields.insert(key).second)
          << element->first.as<std::string>() << ": duplicate " << key;
    }
  }
}
