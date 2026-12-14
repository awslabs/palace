// Copyright Amazon.com, Inc. or its affiliates. All Rights Reserved.
// SPDX-License-Identifier: Apache-2.0

#include <ceed.h>
#include <ceed/backend.h>

int main()
{
  Ceed ceed;
  CeedCall(CeedInit("/cpu/self", &ceed));
  CeedCall(CeedDestroy(&ceed));
  return 0;
}
