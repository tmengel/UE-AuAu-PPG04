#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent6()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8337,227.8704,3638.058);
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
   
   Double_t g_nwindows_cent6_fx1087[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent6_fy1087[8] = { 1528.32, 1451.515, 2633.933, 2249.294, 1818.832, 1388.649, 1019.601, 360.2844 };
   Double_t g_nwindows_cent6_fex1087[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent6_fey1087[8] = { 0, 0.001840563, 0.01482823, 0.04460222, 0.06629243, 0.07968206, 0.0961297, 0.04023675 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent6_fx1087,g_nwindows_cent6_fy1087,g_nwindows_cent6_fex1087,g_nwindows_cent6_fey1087);
   gre->SetName("g_nwindows_cent6");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent61087 = new TH1F("Graph_g_nwindows_cent61087","Graph",100,0,185.8);
   Graph_g_nwindows_cent61087->SetMinimum(1);
   Graph_g_nwindows_cent61087->SetMaximum(3424.113);
   Graph_g_nwindows_cent61087->SetDirectory(nullptr);
   Graph_g_nwindows_cent61087->SetStats(0);
   Graph_g_nwindows_cent61087->SetLineWidth(2);
   Graph_g_nwindows_cent61087->SetMarkerStyle(20);
   Graph_g_nwindows_cent61087->SetMarkerSize(1.2);
   Graph_g_nwindows_cent61087->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent61087->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent61087->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent61087->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent61087->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent61087->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent61087->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent61087->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent61087->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent61087->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent61087->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent61087->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent61087->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent61087->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent61087->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent61087->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent61087->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent61087->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent61087->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent61087->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent61087);
   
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
      tex = new TLatex(0.55,0.75,"12-14%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
