#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent18()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8968,227.8704,3638.415);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_nwindows_cent18_fx1099[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent18_fy1099[8] = { 1528.32, 1451.52, 2634.192, 2250.086, 1819.928, 1389.821, 1021.111, 360.8279 };
   Double_t g_nwindows_cent18_fex1099[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent18_fey1099[8] = { 0, 0, 0.005767914, 0.01876162, 0.02944815, 0.03517239, 0.04380243, 0.01969973 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent18_fx1099,g_nwindows_cent18_fy1099,g_nwindows_cent18_fex1099,g_nwindows_cent18_fey1099);
   gre->SetName("g_nwindows_cent18");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent181099 = new TH1F("Graph_g_nwindows_cent181099","Graph",100,0,185.8);
   Graph_g_nwindows_cent181099->SetMinimum(1);
   Graph_g_nwindows_cent181099->SetMaximum(3424.449);
   Graph_g_nwindows_cent181099->SetDirectory(nullptr);
   Graph_g_nwindows_cent181099->SetStats(0);
   Graph_g_nwindows_cent181099->SetLineWidth(2);
   Graph_g_nwindows_cent181099->SetMarkerStyle(20);
   Graph_g_nwindows_cent181099->SetMarkerSize(1.2);
   Graph_g_nwindows_cent181099->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent181099->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent181099->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent181099->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent181099->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent181099->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent181099->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent181099->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent181099->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent181099->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent181099->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent181099->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent181099->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent181099->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent181099->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent181099->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent181099->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent181099->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent181099->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent181099->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent181099);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.55,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.75,"36-38%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
